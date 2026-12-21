# Pod 5 Lean Inventory — Round 1

- Tree: `c5f2cc0dd3e255de` | tasks: `pod5-lean` | shared task: `task-5`
- Generated (UTC): 2026-12-20T23:41:10.070909+00:00
- Members: 24 (lead + 23 workers)
- Staging: `staging/` scratch copy of `lakefile.toml`, `lake-manifest.json`, `lean-toolchain`, and read-only `ShannonC7/*.lean` sources; Mathlib v4.32.2 olean cache via `lake exe cache get`; lead-built staged modules: `ShannonC7.ComplementDuality`, `ShannonC7.CubicBounds`, `ShannonC7.CycleC7`, `ShannonC7.Decimal`, `ShannonC7.Defs`, `ShannonC7.Fekete`, `ShannonC7.Haemers`, `ShannonC7.Lovasz`, `ShannonC7.LovaszC7`, `ShannonC7.NonPerronBarrier`, `ShannonC7.SmallPowers`, `ShannonC7.StructuralBounds`, `ShannonC7.TrieVerifier`.
- Repository `ShannonC7/`, `lakefile.toml`, `lake-manifest.json` were never modified; no commits/pushes by Pod 5.

## 1. Compiled Lean files and exact logs

| Worker | Lean file | Compile log | Exit | Axioms (log) | Declarations in file |
|---|---|---|---:|---|---|
| `p5-lead` | [LeadAggregate.lean](workers/p5-lead/LeadAggregate.lean) | [log](workers/p5-lead/LeadAggregate.lean.compile.log) | `0` | allowed-only | `lead_c7_indepSet` (theorem), `lead_c7_indepNum_ge_three` (theorem), `lead_c7_indepNum_eq_cycleGraph_indepNum` (theorem) |
| `p5-lead` | [LeadRepoAxiomAudit.lean](workers/p5-lead/LeadRepoAxiomAudit.lean) | [log](workers/p5-lead/LeadRepoAxiomAudit.lean.compile.log) | `0` | allowed-only | — |
| `p5-w01` | [DefsSmoke.lean](workers/p5-w01/DefsSmoke.lean) | [log](workers/p5-w01/DefsSmoke.lean.compile.log) | `0` | allowed-only | `strongProd_adj_iff_of_fst_adj` (theorem), `strongProd_adj_iff_of_snd_adj` (theorem), `strongProd_adj_of_fst_adj` (theorem), `strongProd_adj_of_snd_adj` (theorem), `strongProd_not_adj_iff` (theorem), `strongProd_isClique_product` (theorem), `strongProd_isIndepSet_fst_slice` (theorem) |
| `p5-w02` | [UpperArithmetic.lean](workers/p5-w02/UpperArithmetic.lean) | [log](workers/p5-w02/UpperArithmetic.lean.compile.log) | `0` | allowed-only | `upperQ` (def), `upper_den_eq_power` (theorem), `upperQ_gt_three` (theorem), `upperQ_lt_four` (theorem), `upperQ_cubic_pos` (theorem), `cubic_numerator_eq` (theorem), `cubic_numerator_pos` (theorem), `lovasz_cubic_change_of_variables` (theorem), `lovasz_cubic_discriminant` (theorem), `lovasz_cubic_ivt_bracket` (theorem), `cubic_mod_three_only_trivial_zero` (theorem), `haemers_rank_square_threshold` (theorem) |
| `p5-w03` | [StructuralScratch.lean](workers/p5-w03/StructuralScratch.lean) | [log](workers/p5-w03/StructuralScratch.lean.compile.log) | `0` | allowed-only | `indepNum_strongPowPi_bot` (theorem), `shannonCapacity_le_card` (theorem), `shannonCapacity_bot_eq_card` (theorem), `strongPow_top_adj_succ` (theorem), `indepNum_strongPow_top_le_one` (theorem), `shannonCapacity_top_eq_one` (theorem) |
| `p5-w04` | [FinitePowerArithmetic.lean](workers/p5-w04/FinitePowerArithmetic.lean) | [log](workers/p5-w04/FinitePowerArithmetic.lean.compile.log) | `0` | allowed-only | `pow4_lower_le_upper` (theorem), `pow5_lower_le_upper` (theorem), `pow4_upper_lt_baseline` (theorem), `pow5_upper_lt_baseline` (theorem), `pow4_lower_lt_pow5_lower` (theorem), `pow5_lower_lt_pow6_lower` (theorem), `pow6_lower_lt_pow8_lower` (theorem), `pow8_lower_lt_pow9_lower` (theorem), `pow9_lower_lt_pow10_lower` (theorem), `pow10_lower_lt_pow15_lower` (theorem), `pow15_lower_lt_pow16_lower` (theorem), `pow16_lower_lt_pow17_lower` (theorem) … (+34) |
| `p5-w05` | [LowerHierarchyArithmetic.lean](workers/p5-w05/LowerHierarchyArithmetic.lean) | [log](workers/p5-w05/LowerHierarchyArithmetic.lean.compile.log) | `0` | allowed-only | `c7_lower_num` (def), `c7_lower_den` (def), `c7_portfolio_num` (def), `c7_portfolio_den` (def), `c7_lower_num_m1` (def), `c7_lower_den_m1` (def), `c7_lower_num_parity_peak` (def), `c7_lower_den_parity_peak` (def), `c7_lower_num_w2b` (def), `c7_lower_den_w2b` (def), `c7_lower_num_s3b` (def), `c7_lower_den_s3b` (def) … (+69) |
| `p5-w06` | [SchurProduct2x2.lean](workers/p5-w06/SchurProduct2x2.lean) | [log](workers/p5-w06/SchurProduct2x2.lean.compile.log) | `0` | allowed-only | `det_hadamard_two` (theorem), `det_mul_le_det_hadamard_two` (theorem), `det_mul_lt_det_hadamard_two` (theorem), `hadamard_posSemidef_two` (theorem), `corr2` (def), `corr2_posSemidef` (theorem), `corr2_hadamard_self` (theorem), `corr2_det` (theorem), `corr2_hadamard_self_det` (theorem), `corr2_det_le_hadamard_self_det` (theorem), `corr2_det_lt_hadamard_self_det` (theorem) |
| `p5-w07` | [RecordArithmetic.lean](workers/p5-w07/RecordArithmetic.lean) | [log](workers/p5-w07/RecordArithmetic.lean.compile.log) | `0` | allowed-only | `record_pow8_improvement` (theorem), `record_pow9_hierarchy` (theorem), `record_pow18_improvement` (theorem), `record_pow18_gap` (theorem), `record_pow19_improvement` (theorem), `record_pow19_gap` (theorem), `record_pow20_improvement` (theorem), `record_pow20_gap` (theorem), `record_pow8_lift_arithmetic` (theorem), `record_pow9_s21_lift_arithmetic` (theorem), `record_pow9_s21c2_lift_arithmetic` (theorem), `record_pow18_lift_arithmetic` (theorem) … (+22) |
| `p5-w08` | [SandwichArithmetic.lean](workers/p5-w08/SandwichArithmetic.lean) | [log](workers/p5-w08/SandwichArithmetic.lean.compile.log) | `0` | allowed-only | `ten_pow_twelve_rat` (theorem), `ten_pow_fifteen_rat` (theorem), `canonical_lower_gt_decimal_325884` (theorem), `canonical_lower_gt_325884` (theorem), `canonical_lower_lt_upper_rational` (theorem), `canonical_sandwich_thresholds` (theorem), `sqrt5_lower_sq_gt_five` (theorem), `sqrt5_upper_sq_lt_five` (theorem), `sqrt5_rational_bracket` (theorem), `complement_lower_strict_improvement` (theorem), `canonical_lower_gt_sqrt5_upper_bracket` (theorem), `canonical_lower_gt_three` (theorem) … (+3) |
| `p5-w09` | [StrongProductAlgebra.lean](workers/p5-w09/StrongProductAlgebra.lean) | [log](workers/p5-w09/StrongProductAlgebra.lean.compile.log) | `0` | allowed-only | `strongProdBotRightIso` (def), `strongProdBotLeftIso` (def), `strongProdPUnitLeft` (def), `strongProdPUnitBotRight` (def), `strongProd_bot_adj` (theorem), `strongProd_bot_adj_left` (theorem), `strongPowPiCongr` (def), `strongPowPiCongr_apply` (theorem), `strongPowPiCongr_symm_apply` (theorem), `indepNum_strongPowPi_congr` (theorem), `indepNum_strongProdBot_right` (theorem), `indepNum_strongProdBot_left` (theorem) … (+2) |
| `p5-w10` | [StrongPowPiBasic.lean](workers/p5-w10/StrongPowPiBasic.lean) | [log](workers/p5-w10/StrongPowPiBasic.lean.compile.log) | `0` | allowed-only | `indepNum_bot_eq_card` (theorem), `strongPowPiZeroIndepNum` (theorem), `strongPowPiOneIso` (def), `strongPowPiOneIndepNum` (theorem), `strongPowPiSuccIso` (def), `strongPowPiSuccIsoRight` (def), `strongPowPiSuccIndepNum` (theorem), `strongPowPiSuccIndepNumRight` (theorem), `strongPowPiCongr` (def), `strongPowPiCongr_apply` (theorem), `strongPowPiBotIndepNum` (theorem) |
| `p5-w11` | [IndependenceMonotonicity.lean](workers/p5-w11/IndependenceMonotonicity.lean) | [log](workers/p5-w11/IndependenceMonotonicity.lean.compile.log) | `0` | allowed-only | `indepNum_anti_mono` (theorem), `strongPow_anti_mono` (theorem), `strongPow_indepNum_anti_mono` (theorem), `strongPowPi_anti_mono` (theorem), `strongPowPi_indepNum_anti_mono` (theorem), `shannonCapacity_anti_mono_of_indepNum_le` (theorem), `shannonCapacity_anti_mono` (theorem) |
| `p5-w12` | [SubmultCapacityUpper.lean](workers/p5-w12/SubmultCapacityUpper.lean) | [log](workers/p5-w12/SubmultCapacityUpper.lean.compile.log) | `0` | allowed-only | `shannonCapacity_le_of_submult` (theorem), `ScratchSubmult` (structure), `StrongPowPosV` (def), `instFintypeStrongPowPosV` (instance), `strongPowPos` (def), `strongPowIsoStrongPowPos` (def), `pow_indepNum_le_of_submult` (theorem), `shannonCapacity_le_of_scratchSubmult` (theorem), `shannonCapacity_le_of_functional` (theorem) |
| `p5-w13` | [ComplementDualityAbstract.lean](workers/p5-w13/ComplementDualityAbstract.lean) | [log](workers/p5-w13/ComplementDualityAbstract.lean.compile.log) | `0` | allowed-only | `diag_isIndepSet` (theorem), `card_le_prod_compl_indepNum` (theorem), `AbstractSubmultFunctional` (structure), `val_nonneg` (theorem), `card_le_mul_val_compl` (theorem), `card_lt_mul_of_val_lt` (theorem), `card_div_lt_val_compl` (theorem), `val_compl_gt_of_mul_le_card` (theorem), `complement_duality_squeeze` (theorem), `fin_card_le_mul_val_compl` (theorem), `fin_card_div_lt_val_compl` (theorem) |
| `p5-w14` | [AntiblockingBodyAxioms.lean](workers/p5-w14/AntiblockingBodyAxioms.lean) | [log](workers/p5-w14/AntiblockingBodyAxioms.lean.compile.log) | `0` | allowed-only | `strongProd` (def), `strongProd_adj` (theorem), `AntiblockingBodyFamily` (structure), `card_mul_le_one` (theorem), `C7` (abbrev), `C7bar` (abbrev), `diag` (def), `diag_card` (theorem), `diag_isIndepSet` (theorem), `seven_mul_le_one` (theorem), `complement_uniform_le_inv` (theorem), `complement_uniform_lt_one` (theorem) … (+2) |
| `p5-w15` | [PowerLowerBound.lean](workers/p5-w15/PowerLowerBound.lean) | [log](workers/p5-w15/PowerLowerBound.lean.compile.log) | `0` | allowed-only | `indepNum_pow_le_strongPow` (theorem), `exists_indepSet_card_pow` (theorem), `indepNum_le_strongPow_pow_root` (theorem), `shannonCapacity_ge_indepNum` (theorem), `indepNum_rpow_le_shannonCapacity` (theorem) |
| `p5-w16` | [GateThresholdArithmetic.lean](workers/p5-w16/GateThresholdArithmetic.lean) | [log](workers/p5-w16/GateThresholdArithmetic.lean.compile.log) | `0` | allowed-only | `sqrt5_15dp_lower_sq_lt_five` (theorem), `sqrt5_15dp_upper_sq_gt_five` (theorem), `gate2_sqrt5_15dp_bracket` (theorem), `sqrt5_18dp_lower_sq_lt_five` (theorem), `sqrt5_18dp_upper_sq_gt_five` (theorem), `gate2_sqrt5_18dp_bracket` (theorem), `sqrt5_12dp_lower_sq_lt_five` (theorem), `sqrt5_12dp_upper_sq_gt_five` (theorem), `sqrt5_12dp_lt_15dp_lower` (theorem), `sqrt5_15dp_lower_lt_upper` (theorem), `sqrt5_15dp_lower_lt_18dp_lower` (theorem), `sqrt5_18dp_upper_lt_15dp_upper` (theorem) … (+36) |
| `p5-w17` | [SchurProduct2x2.lean](workers/p5-w17/SchurProduct2x2.lean) | [log](workers/p5-w17/SchurProduct2x2.lean.compile.log) | `0` | allowed-only | `PSD2` (def), `QForm2` (def), `psd2_zero` (theorem), `psd2_one` (theorem), `psd2_smul` (theorem), `psd2_iff_quadratic_nonnegative` (theorem), `psd2_add` (theorem), `hadamard_psd2` (theorem), `psd2_entrywisePow` (theorem), `psd2_hadamardSquare` (theorem), `gram2_psd2` (theorem), `gram2_hadamard_psd2` (theorem) … (+2) |
| `p5-w18` | [GibbsKL.lean](workers/p5-w18/GibbsKL.lean) | [log](workers/p5-w18/GibbsKL.lean.compile.log) | `0` | allowed-only | `log_le_sub_one` (theorem), `one_sub_inv_le_log` (theorem), `klDiv` (def), `sub_le_mul_log_div` (theorem), `klDiv_ge_one_sub_sum` (theorem), `klDiv_nonneg` (theorem), `klDiv_self` (theorem), `entropy` (def), `spectralFunctional` (def), `entropy_nonneg` (theorem), `spectralFunctional_eq_klDiv_add_entropy` (theorem), `spectralFunctional_ge_entropy_add_one_sub_sum` (theorem) … (+5) |
| `p5-w19` | [OrthonormalRepBound.lean](workers/p5-w19/OrthonormalRepBound.lean) | [log](workers/p5-w19/OrthonormalRepBound.lean.compile.log) | `0` | allowed-only | `linearIndependent_of_pairwise_orthogonal` (theorem), `card_le_euclidean_of_pairwise_orthogonal` (theorem), `card_le_euclidean_of_unit_pairwise_orthogonal` (theorem), `OrthonormalRep` (structure), `indepSet_card_le` (theorem), `indepNum_le` (theorem), `indepNum_le_real` (theorem) |
| `p5-w20` | [HaemersFiniteBound.lean](workers/p5-w20/HaemersFiniteBound.lean) | [log](workers/p5-w20/HaemersFiniteBound.lean.compile.log) | `0` | allowed-only | `IsFittingMatrix` (structure), `principal_submatrix_eq_diagonal` (theorem), `rank_principal_submatrix_eq_card` (theorem), `card_le_rank_of_fitting` (theorem), `indepNum_le_rank_of_fitting` (theorem), `exists_mul_eq_of_rank` (theorem), `rank_kronecker_le` (theorem), `strongProd` (def), `strongProd_adj` (theorem), `eq_or_strongProd_adj` (theorem), `IsFittingMatrix.kronecker` (theorem), `indepNum_strongProd_le_rank_mul` (theorem) |
| `p5-w21` | [FractionalCliqueCover.lean](workers/p5-w21/FractionalCliqueCover.lean) | [log](workers/p5-w21/FractionalCliqueCover.lean.compile.log) | `0` | allowed-only | `indepNum_le_sum_of_fractionalCliqueCover` (theorem), `indepNum_le_sum_of_fractionalCliqueCover_of_fintype` (theorem), `next7` (def), `edge7` (def), `cycle7_edge_isClique` (lemma), `cycle7_edge_cover` (lemma), `cycle7_indepNum_le_seven_halves` (theorem) |
| `p5-w22` | [OddCycleIndependence.lean](workers/p5-w22/OddCycleIndependence.lean) | [log](workers/p5-w22/OddCycleIndependence.lean.compile.log) | `0` | allowed-only | `c7_disjoint_translate` (theorem), `c7_indepSet_card_le_three` (theorem), `c7_witness_isIndepSet` (theorem), `c7_witness_card` (theorem), `c7_indepNum_ge_three` (theorem), `c7_indepNum_le_three` (theorem), `c7_indepNum_eq_three` (theorem), `cycleGraph7_indepNum_eq_three` (theorem) |
| `p5-w23` | [GraphComplementBasics.lean](workers/p5-w23/GraphComplementBasics.lean) | [log](workers/p5-w23/GraphComplementBasics.lean.compile.log) | `0` | allowed-only | `compl_adj_iff` (theorem), `compl_compl_eq` (theorem), `isIndepSet_compl_iff_isClique` (theorem), `isClique_compl_iff_isIndepSet` (theorem), `cliqueNum_compl_eq_indepNum` (theorem), `indepNum_compl_eq_cliqueNum` (theorem), `indepNum_le_iff_cliqueNum_compl_le` (theorem), `cliqueNum_le_iff_indepNum_compl_le` (theorem), `cliqueNum_le_card` (theorem), `compl_induce` (theorem), `complIso` (def), `iso_cliqueNum_eq` (theorem) |

Axiom-check evidence extracted verbatim from each compile log is in `LEAN_INVENTORY.json` under `compiled_files[*].axiom_checks` (262 checks). All checked theorems depend only on `{propext, Classical.choice, Quot.sound}`; no `sorryAx`. `p5-w21` has `open Classical`, so Lean's `#print axioms` abbreviates its allowed axiom `Classical.choice` as `choice`; it is normalized to `Classical.choice` in the JSON.

## 2. Per-worker status and deliverables

| Worker | Files | Status | Complete | Inventory |
|---|---|---|---|---|
| `p5-lead` | `LeadAggregate.lean`, `LeadAggregate.lean.compile.log`, `LeadRepoAxiomAudit.lean`, `LeadRepoAxiomAudit.lean.compile.log`, `README.md`, `submission.json` | proved (Lean) | yes | no |
| `p5-w01` | `DefsSmoke.lean`, `DefsSmoke.lean.compile.log`, `README.md`, `inventory.json`, `submission.json` | proved (Lean) | yes | yes |
| `p5-w02` | `README.md`, `UpperArithmetic.lean`, `UpperArithmetic.lean.compile.log`, `inventory.json`, `submission.json` | proved (Lean) | yes | yes |
| `p5-w03` | `README.md`, `StructuralScratch.lean`, `StructuralScratch.lean.compile.log`, `inventory.json`, `submission.json` | proved (Lean) | yes | yes |
| `p5-w04` | `FinitePowerArithmetic.lean`, `FinitePowerArithmetic.lean.compile.log`, `README.md`, `check_arithmetic.output.txt`, `check_arithmetic.py`, `inventory.json`, `submission.json` | proved (Lean) | yes | yes |
| `p5-w05` | `LowerHierarchyArithmetic.lean`, `LowerHierarchyArithmetic.lean.compile.log`, `README.md`, `build_inventory.py`, `inventory.json`, `submission.json`, `verify_arithmetic.out`, `verify_arithmetic.py` | proved (Lean) | yes | yes |
| `p5-w06` | `README.md`, `SchurProduct2x2.lean`, `SchurProduct2x2.lean.compile.log`, `inventory.json`, `submission.json` | proved (Lean) | yes | yes |
| `p5-w07` | `README.md`, `RecordArithmetic.lean`, `RecordArithmetic.lean.compile.log`, `inventory.json`, `submission.json` | proved (Lean) | yes | yes |
| `p5-w08` | `MAIN_API_MAP.md`, `README.md`, `SandwichArithmetic.lean`, `SandwichArithmetic.lean.compile.log`, `inventory.json`, `submission.json`, `verify_arithmetic.out`, `verify_arithmetic.py` | proved (Lean) | yes | yes |
| `p5-w09` | `README.md`, `StrongProductAlgebra.lean`, `StrongProductAlgebra.lean.compile.log`, `submission.json` | proved (Lean) | yes | no |
| `p5-w10` | `README.md`, `StrongPowPiBasic.lean`, `StrongPowPiBasic.lean.compile.log`, `submission.json` | proved (Lean) | yes | no |
| `p5-w11` | `IndependenceMonotonicity.lean`, `IndependenceMonotonicity.lean.compile.log`, `README.md`, `submission.json` | proved (Lean) | yes | no |
| `p5-w12` | `README.md`, `SubmultCapacityUpper.lean`, `SubmultCapacityUpper.lean.compile.log`, `submission.json` | proved (Lean) | yes | no |
| `p5-w13` | `ComplementDualityAbstract.lean`, `ComplementDualityAbstract.lean.compile.log`, `README.md`, `submission.json` | proved (Lean) | yes | no |
| `p5-w14` | `AntiblockingBodyAxioms.lean`, `AntiblockingBodyAxioms.lean.compile.log`, `README.md`, `submission.json` | proved (Lean) | yes | no |
| `p5-w15` | `PowerLowerBound.lean`, `PowerLowerBound.lean.compile.log`, `README.md`, `submission.json` | proved (Lean) | yes | no |
| `p5-w16` | `GateThresholdArithmetic.lean`, `GateThresholdArithmetic.lean.compile.log`, `README.md`, `submission.json`, `verify_thresholds.out`, `verify_thresholds.py` | proved (Lean) | yes | no |
| `p5-w17` | `README.md`, `SchurProduct2x2.lean`, `SchurProduct2x2.lean.compile.log`, `submission.json` | proved (Lean) | yes | no |
| `p5-w18` | `GibbsKL.lean`, `GibbsKL.lean.compile.log`, `README.md`, `submission.json` | proved (Lean) | yes | no |
| `p5-w19` | `OrthonormalRepBound.lean`, `OrthonormalRepBound.lean.compile.log`, `README.md`, `submission.json` | proved (Lean) | yes | no |
| `p5-w20` | `HaemersFiniteBound.lean`, `HaemersFiniteBound.lean.compile.log`, `README.md`, `submission.json` | proved (Lean) | yes | no |
| `p5-w21` | `FractionalCliqueCover.lean`, `FractionalCliqueCover.lean.compile.log`, `README.md`, `submission.json` | proved (Lean) | yes | no |
| `p5-w22` | `OddCycleIndependence.lean`, `OddCycleIndependence.lean.compile.log`, `README.md`, `submission.json` | proved (Lean) | yes | no |
| `p5-w23` | `GraphComplementBasics.lean`, `GraphComplementBasics.lean.compile.log`, `README.md`, `submission.json` | proved (Lean) | yes | no |

## 3. Reusable existing definitions (from worker inventories)

| Module | Name | Kind | Signature / summary |
|---|---|---|---|
| `ShannonC7.Defs` | `ShannonC7.strongProd` | def | strongProd {V : Type u} {W : Type v} (G : SimpleGraph V) (H : SimpleGraph W) : SimpleGraph (V × W) |
| `ShannonC7.Defs` | `ShannonC7.StrongPowV` | def | StrongPowV (V : Type u) : ℕ → Type u |
| `ShannonC7.Defs` | `ShannonC7.strongPow` | def | strongPow {V : Type u} (G : SimpleGraph V) : (d : ℕ) → SimpleGraph (StrongPowV V d) |
| `ShannonC7.Defs` | `ShannonC7.strongPowPi` | def | strongPowPi {V : Type u} (G : SimpleGraph V) (d : ℕ) : SimpleGraph (Fin d → V) |
| `ShannonC7.Defs` | `ShannonC7.strongPowEquivPi` | def | strongPowEquivPi {V : Type u} (G : SimpleGraph V) : (d : ℕ) → strongPow G d ≃g strongPowPi G d |
| `ShannonC7.Defs` | `ShannonC7.strongProdCongr` | def | strongProdCongr {V₁ V₂ W₁ W₂ : Type*} {G₁ : SimpleGraph V₁} {G₂ : SimpleGraph V₂} {H₁ : SimpleGraph W₁} {H₂ : SimpleGraph W₂} (eG : G₁ ≃g G₂) (eH : H₁ ≃g H₂) : G₁ ⊠ H₁ ≃g G₂ ⊠ H₂ |
| `ShannonC7.Defs` | `ShannonC7.strongPowCongr` | def | strongPowCongr {V : Type u} {W : Type v} {G : SimpleGraph V} {H : SimpleGraph W} (e : G ≃g H) : (d : ℕ) → strongPow G d ≃g strongPow H d |
| `ShannonC7.Defs` | `ShannonC7.shannonSet` | def | shannonSet {V : Type*} [Fintype V] (G : SimpleGraph V) : Set ℝ |
| `ShannonC7.Defs` | `ShannonC7.shannonCapacity` | def | shannonCapacity {V : Type*} [Fintype V] (G : SimpleGraph V) : ℝ |
| `ShannonC7.Defs` | `ShannonC7.instDecidableRelStrongProd` | instance | instDecidableRelStrongProd {V : Type u} {W : Type v} [DecidableEq V] [DecidableEq W] (G : SimpleGraph V) (H : SimpleGraph W) [DecidableRel G.Adj] [DecidableRel H.Adj] : DecidableRel (G ⊠ H).Adj |
| `ShannonC7.Defs` | `ShannonC7.instFintypeStrongPowV` | instance | instFintypeStrongPowV {V : Type u} [Fintype V] : ∀ d, Fintype (StrongPowV V d) |
| `ShannonC7.Defs` | `ShannonC7.instDecidableEqStrongPowV` | instance | instDecidableEqStrongPowV {V : Type u} [DecidableEq V] : ∀ d, DecidableEq (StrongPowV V d) |
| `ShannonC7.Defs` | `ShannonC7.instNonemptyStrongPowV` | instance | instNonemptyStrongPowV {V : Type u} [Nonempty V] : ∀ d, Nonempty (StrongPowV V d) |
| `ShannonC7.Defs` | `ShannonC7.instDecidableRelStrongPow` | instance | instDecidableRelStrongPow {V : Type u} [DecidableEq V] (G : SimpleGraph V) [DecidableRel G.Adj] : ∀ d, DecidableRel (strongPow G d).Adj |
| `ShannonC7.Defs` | `ShannonC7.instDecidableRelStrongPowPi` | instance | instDecidableRelStrongPowPi {V : Type u} [DecidableEq V] (G : SimpleGraph V) [DecidableRel G.Adj] (d : ℕ) : DecidableRel (strongPowPi G d).Adj |
| `ShannonC7.Fekete` | `ShannonC7.strongProdComm` | def | strongProdComm {V : Type u} {W : Type v} (G : SimpleGraph V) (H : SimpleGraph W) : G ⊠ H ≃g H ⊠ G |
| `ShannonC7.Fekete` | `ShannonC7.strongProdAssoc` | def | strongProdAssoc {U : Type u} {V : Type v} {W : Type w} (G : SimpleGraph U) (H : SimpleGraph V) (K : SimpleGraph W) : (G ⊠ H) ⊠ K ≃g G ⊠ (H ⊠ K) |
| `ShannonC7.Fekete` | `ShannonC7.strongProdPUnitRight` | def | strongProdPUnitRight {V : Type u} (G : SimpleGraph V) : G ≃g G ⊠ (⊥ : SimpleGraph PUnit.{v + 1}) |
| `ShannonC7.Fekete` | `ShannonC7.strongPowAddEquiv` | def | strongPowAddEquiv {V : Type*} (G : SimpleGraph V) (m : ℕ) : (n : ℕ) → strongPow G (m + n) ≃g strongPow G m ⊠ strongPow G n |
| `ShannonC7.CycleC7` | `ShannonC7.C7` | def | C7 : SimpleGraph (ZMod 7) |
| `ShannonC7.CycleC7` | `ShannonC7.c7IsoCycleGraph` | def | c7IsoCycleGraph : C7 ≃g SimpleGraph.cycleGraph 7 |
| `ShannonC7.CycleC7` | `ShannonC7.c7IsoCirculant` | def | c7IsoCirculant : C7 ≃g SimpleGraph.circulantGraph ({1} : Set (ZMod 7)) |
| `ShannonC7.CycleC7` | `ShannonC7.C5` | def | C5 : SimpleGraph (Fin 5) |
| `ShannonC7.Lovasz` | `ShannonC7.LovaszCert` | structure | LovaszCert {V : Type*} [Fintype V] (G : SimpleGraph V) (β : ℝ) : Type* |
| `ShannonC7.Lovasz` | `ShannonC7.LovaszCert.withBeta` | def | LovaszCert G β₁ → β₁ = β₂ → LovaszCert G β₂ |
| `ShannonC7.Lovasz` | `ShannonC7.LovaszCert.unit` | def | LovaszCert (⊥ : SimpleGraph PUnit.{u + 1}) 1 |
| `ShannonC7.Lovasz` | `ShannonC7.LovaszCert.prod` | def | LovaszCert G β₁ → LovaszCert H β₂ → LovaszCert (G ⊠ H) (β₁ * β₂) |
| `ShannonC7.Lovasz` | `ShannonC7.LovaszCert.pow` | def | LovaszCert G β → (d : ℕ) → LovaszCert (strongPow G d) (β ^ d) |
| `ShannonC7.Lovasz` | `ShannonC7.LovaszCert.ofOrthonormalRep` | def | (hβ : 0 < β) → (u : V → E) → (c : E) → ‖c‖ = 1 → (∀ v, ‖u v‖ = 1) → (∀ i j, i ≠ j → ¬ G.Adj i j → inner ℝ (u i) (u j) = 0) → (∀ v, β ≤ (inner ℝ c (u v)) ^ 2) → LovaszCert G β |
| `ShannonC7.Lovasz` | `ShannonC7.c5LovaszCert` | def | LovaszCert (SimpleGraph.cycleGraph 5) (Real.cos (Real.pi / 5) / (1 + Real.cos (Real.pi / 5))) |
| `ShannonC7.LovaszC7` | `ShannonC7.lovaszThetaC7` | def | lovaszThetaC7 : ℝ := (7 * Real.cos (Real.pi / 7)) / (1 + Real.cos (Real.pi / 7)) |
| `ShannonC7.LovaszC7` | `ShannonC7.oddCycleLovaszCert` | def | (k : ℕ) → 1 ≤ k → LovaszCert (SimpleGraph.cycleGraph (2 * k + 1)) ((1 + Real.cos (Real.pi / (2 * k + 1 : ℝ))) / ((2 * k + 1 : ℝ) * Real.cos (Real.pi / (2 * k + 1 : ℝ)))) |
| `ShannonC7.LovaszC7` | `ShannonC7.c7LovaszCert` | def | LovaszCert (SimpleGraph.cycleGraph 7) lovaszThetaC7⁻¹ |
| `ShannonC7.LovaszC7` | `ShannonC7.oddCycleComplLovaszCert` | def | (k : ℕ) → 1 ≤ k → LovaszCert (SimpleGraph.cycleGraph (2 * k + 1))ᶜ (Real.cos (Real.pi / (2 * k + 1 : ℝ)) / (1 + Real.cos (Real.pi / (2 * k + 1 : ℝ)))) |
| `ShannonC7.Haemers` | `ShannonC7.IsFittingMatrix` | structure | IsFittingMatrix {V : Type u} {F : Type v} [Zero F] (G : SimpleGraph V) (M : Matrix V V F) : Prop |
| `ShannonC7.Haemers` | `ShannonC7.kroneckerPow` | def | (M : Matrix V V F) → (d : ℕ) → Matrix (StrongPowV V d) (StrongPowV V d) F |
| `ShannonC7.NonPerronBarrier` | `ShannonC7.lovaszCubicPoly` | def | lovaszCubicPoly : ℚ[X] := X ^ 3 + C 7 * X ^ 2 - C 49 * X + C 49 |
| `ShannonC7.NonPerronBarrier` | `ShannonC7.IsPerronNumber` | def | IsPerronNumber (α : ℝ) : Prop := 0 < α ∧ ∃ p : ℤ[X], p.Monic ∧ p.eval₂ (Int.castRingHom ℝ) α = 0 ∧ ∀ β : ℝ, β ≠ α → p.eval₂ (Int.castRingHom ℝ) β = 0 → \|β\| < α |
| `ShannonC7.StructuralBounds` | `ShannonC7.FracCliqueCover` | structure | FracCliqueCover {V : Type*} [Fintype V] (G : SimpleGraph V) where weight : Finset V → ℝ; nonneg : ∀ C, 0 ≤ weight C; clique_of_pos : ∀ C, 0 < weight C → G.IsClique (C : Set V); cover : ∀ v : V, 1 ≤ ∑ C : Finset V, if v ∈ C then weight C else 0 |
| `ShannonC7.StructuralBounds` | `ShannonC7.FracCliqueCover.total` | def | FracCliqueCover.total (c : FracCliqueCover G) : ℝ := ∑ C : Finset V, c.weight C |
| `ShannonC7.StructuralBounds` | `ShannonC7.fracCliqueCoverNum` | noncomputable def | fracCliqueCoverNum (G : SimpleGraph V) : ℝ := sInf {x : ℝ \| ∃ c : FracCliqueCover G, c.total = x} |
| `ShannonC7.StructuralBounds` | `ShannonC7.FracCliqueCover.ofFamily` | noncomputable def | FracCliqueCover.ofFamily (G) (C : ι → Finset V) (w : ι → ℝ) (hw_nonneg) (hC_clique) (hcover) : FracCliqueCover G |
| `ShannonC7.StructuralBounds` | `ShannonC7.FracCliqueCover.prod` | noncomputable def | FracCliqueCover.prod (c₁ : FracCliqueCover G) (c₂ : FracCliqueCover H) : FracCliqueCover (G ⊠ H) |
| `ShannonC7.StructuralBounds` | `ShannonC7.FracCliqueCover.pow` | noncomputable def | FracCliqueCover.pow (c : FracCliqueCover G) : (d : ℕ) → FracCliqueCover (strongPow G d) |
| `ShannonC7.StructuralBounds` | `ShannonC7.FracIndepSet` | structure | FracIndepSet {V : Type*} [Fintype V] (G : SimpleGraph V) where weight : V → ℝ; nonneg : ∀ v, 0 ≤ weight v; clique_le_one : ∀ C : Finset V, G.IsClique (C : Set V) → ∑ v ∈ C, weight v ≤ 1 |
| `ShannonC7.StructuralBounds` | `ShannonC7.fracIndepNum` | noncomputable def | fracIndepNum (G : SimpleGraph V) : ℝ := sSup {x : ℝ \| ∃ y : FracIndepSet G, y.total = x} |
| `ShannonC7.StructuralBounds` | `ShannonC7.IsVertexTransitive` | def | IsVertexTransitive (G : SimpleGraph V) : Prop := ∀ u v : V, ∃ e : G ≃g G, e u = v |
| `ShannonC7.StructuralBounds` | `ShannonC7.lovaszThetaOddCycle` | noncomputable def | lovaszThetaOddCycle (k : ℕ) : ℝ := ((2*k+1 : ℝ) * Real.cos (Real.pi / (2*k+1 : ℝ))) / (1 + Real.cos (Real.pi / (2*k+1 : ℝ))) |
| `ShannonC7.StructuralBounds` | `ShannonC7.lovaszThetaOddCycleCompl` | noncomputable def | lovaszThetaOddCycleCompl (k : ℕ) : ℝ := 1 + (Real.cos (Real.pi / (2*k+1 : ℝ)))⁻¹ |
| `ShannonC7.StructuralBounds` | `ShannonC7.lovaszThetaC7Compl` | noncomputable def | lovaszThetaC7Compl : ℝ := 1 + (Real.cos (Real.pi / 7))⁻¹ |
| `ShannonC7.StructuralBounds` | `ShannonC7.torusBox` | def | torusBox (n d : ℕ) [NeZero n] (u : Fin d → ZMod n) : Finset (Fin d → ZMod n) := Fintype.piFinset fun i => {u i, u i + 1} |
| `ShannonC7.StructuralBounds` | `ShannonC7.cyclicDist` | def | cyclicDist (n : ℕ) (a b : ZMod n) : ℕ := min (a - b).val (b - a).val |
| `ShannonC7.StructuralBounds` | `ShannonC7.lexIndepBlowup` | def | lexIndepBlowup (G : SimpleGraph V) (k : ℕ) : SimpleGraph (V × Fin k) where Adj x y := G.Adj x.1 y.1 |
| `ShannonC7.StructuralBounds` | `ShannonC7.HasCliqueCover` | def | HasCliqueCover (G : SimpleGraph V) (m : ℕ) : Prop := ∃ C : Fin m → Finset V, (∀ j, G.IsClique (C j : Set V)) ∧ ∀ v : V, ∃ j, v ∈ C j |
| `ShannonC7.StructuralBounds` | `ShannonC7.lovaszTheta` | noncomputable def | lovaszTheta (G : SimpleGraph V) : ℝ := sSup {t : ℝ \| ∃ X : Matrix V V ℝ, X.PosSemidef ∧ X.trace = 1 ∧ (∀ i j, G.Adj i j → X i j = 0) ∧ t = ∑ i, ∑ j, X i j} |
| `ShannonC7.StructuralBounds` | `ShannonC7.schrijverTheta` | noncomputable def | schrijverTheta (G : SimpleGraph V) : ℝ := sSup {t : ℝ \| ∃ X : Matrix V V ℝ, X.PosSemidef ∧ X.trace = 1 ∧ (∀ i j, G.Adj i j → X i j = 0) ∧ (∀ i j, 0 ≤ X i j) ∧ t = ∑ i, ∑ j, X i j} |
| `ShannonC7.StructuralBounds` | `ShannonC7.SchrijverCert` | structure | SchrijverCert {V : Type*} [Fintype V] (G : SimpleGraph V) (β : ℝ) where W : Matrix V V ℝ; hβ : 0 < β; symm : W.IsSymm; diag_le_one : ∀ i, W i i ≤ 1; nonadj_nonpos : ∀ i j, i ≠ j → ¬ G.Adj i j → W i j ≤ 0; psd : (W - β • Matrix.of (fun _ _ => (1 : ℝ))).PosSe… |
| `ShannonC7.StructuralBounds` | `ShannonC7.hammingWeight5` | def | hammingWeight5 (n : ℕ) : ℕ := ∑_{i<5} (n.testBit i).toNat |
| `ShannonC7.StructuralBounds` | `ShannonC7.gilbert32` | def | gilbert32 : SimpleGraph (Fin 32) where Adj u v := u ≠ v ∧ let d := hammingWeight5 (u.val ^^^ v.val); d = 1 ∨ d = 2 |
| `ShannonC7.StructuralBounds` | `ShannonC7.haemers27` | def | haemers27 : SimpleGraph (Fin 27) where Adj i j := (haemers27Mask i).testBit j.val |
| `ShannonC7.StructuralBounds` | `ShannonC7.schlafli27` | def | schlafli27 : SimpleGraph (Fin 27) := haemers27ᶜ |
| `ShannonC7.StructuralBounds` | `ShannonC7.haemers27FittingMatrix` | def | haemers27FittingMatrix (F : Type*) [Ring F] : Matrix (Fin 27) (Fin 27) F := Matrix.of fun i j => ∑ k : Fin 7, (haemers27UInt i k : F) * (haemers27VInt j k : F) |
| `ShannonC7.StructuralBounds` | `ShannonC7.FracHaemersRep` | structure | FracHaemersRep {V : Type*} (G : SimpleGraph V) (F : Type*) [Field F] (s d : ℕ) where hs : 0 < s; A : V → Matrix (Fin s) (Fin d) F; B : V → Matrix (Fin d) (Fin s) F; diag_unit : ∀ v, IsUnit (A v * B v); nonadj_zero : ∀ u v, u ≠ v → ¬ G.Adj u v → A u * B v = 0 |
| `ShannonC7.StructuralBounds` | `ShannonC7.fracHaemers` | noncomputable def | fracHaemers (F : Type*) [Field F] (G : SimpleGraph V) : ℝ := sInf {q : ℝ \| ∃ s d, ∃ _ : FracHaemersRep G F s d, q = (d : ℝ) / (s : ℝ)} |
| `ShannonC7.ComplementDuality` | `ShannonC7.SubmultGraphFunctional` | structure | SubmultGraphFunctional where val : ∀ {V : Type} [Fintype V], SimpleGraph V → ℝ; ge_indepNum : ∀ {V : Type} [Fintype V] (G : SimpleGraph V), (G.indepNum : ℝ) ≤ val G; submult : ∀ {V W : Type} [Fintype V] [Fintype W] (G : SimpleGraph V) (H : SimpleGraph W), v… |
| `ShannonC7.AsymptoticSpectrumProbe` | `ShannonC7.LovaszCert.lexIndepBlowup` | def | LovaszCert.lexIndepBlowup (G : SimpleGraph V) {β : ℝ} (cert : LovaszCert G β) {s : ℕ} (hs : 0 < s) : LovaszCert (ShannonC7.lexIndepBlowup G s) (β / (s : ℝ)) |
| `ShannonC7.AsymptoticSpectrumProbe` | `ShannonC7.ProjRep` | structure | ProjRep {V : Type*} (G : SimpleGraph V) (d r : ℕ) where hr : 0 < r; B : V → Matrix (Fin d) (Fin r) ℝ; col_orthonormal : ∀ v, (B v)ᵀ * B v = 1; nonadj_orth : ∀ u v, u ≠ v → ¬ G.Adj u v → (B u)ᵀ * B v = 0 |
| `ShannonC7.AsymptoticSpectrumProbe` | `ShannonC7.ProjRep.projector` | def | ProjRep.projector (rep : ProjRep G d r) (v : V) : Matrix (Fin d) (Fin d) ℝ := B v * (B v)ᵀ |
| `ShannonC7.AsymptoticSpectrumProbe` | `ShannonC7.ProjRep.toFracHaemersRep` | def | ProjRep.toFracHaemersRep (rep : ProjRep G d r) : FracHaemersRep G ℝ r d |
| `ShannonC7.AsymptoticSpectrumProbe` | `ShannonC7.c7NonnegPrimal` | noncomputable def | c7NonnegPrimal : Matrix (Fin 7) (Fin 7) ℝ := Matrix.of fun i j => (Real.cos (6 * Real.pi * ((i.val : ℝ) - (j.val : ℝ)) / 7) + Real.cos (Real.pi / 7)) / (7 * (1 + Real.cos (Real.pi / 7))) |
| `ShannonC7.SmallPowers` | `ShannonC7.isoCompl` | def | isoCompl {V W : Type*} {G : SimpleGraph V} {H : SimpleGraph W} (e : G ≃g H) : Gᶜ ≃g Hᶜ |
| `ShannonC7.SmallPowers` | `ShannonC7.c7Pow3Trie` | def | c7Pow3Trie : Trie7 3 |
| `ShannonC7.SmallPowers` | `ShannonC7.c7Pow4Trie` | def | c7Pow4Trie : Trie7 4 |
| `ShannonC7.SmallPowers` | `ShannonC7.ps367Slice0..ps367Slice6` | def | ps367Slice{k} : Trie7 4  (k = 0..6) |
| `ShannonC7.SmallPowers` | `ShannonC7.polakSchrijver367Trie` | def | polakSchrijver367Trie : Trie7 5 |
| `ShannonC7.AlphaC7Cube` | `ShannonC7.p4Certs0 / p4Certs1 / p4Certs2` | def | private def p4Certs* : ... |
| `ShannonC7.AlphaC7Cube` | `ShannonC7.p5Certs0 / p5Certs1 / p5Certs2` | def | private def p5Certs* : ... |
| `ShannonC7.AlphaC7Cube` | `ShannonC7.CubeSlices` | structure | private structure CubeSlices |
| `ShannonC7.AlphaC7Cube` | `ShannonC7.Aut2 / Row7N / Grid49 / Constr2D / Tree10` | structure/inductive | private structures and inductives |
| `ShannonC7.AlphaC7Cube` | `ShannonC7.checkAll / checkAll4 / checkC2Aux / checkFarkas2D / checkFarkas3D / checkSqCase / checkP4Case / checkP5Case` | def | private def ... : Bool |
| `ShannonC7.AlphaC7Quad` | `ShannonC7.QuadCoreTest.Set343` | structure | private structure Set343 |
| `ShannonC7.AlphaC7Quad` | `ShannonC7.QuadCoreTest.Aut3` | structure | private structure Aut3 |
| `ShannonC7.AlphaC7Quad` | `ShannonC7.QuadCoreTest.QuadSlices` | structure | private structure QuadSlices |
| `ShannonC7.AlphaC7Quad` | `ShannonC7.QuadCoreTest.c7QuadIsoPi` | def | (C7 ⊠ (C7 ⊠ (C7 ⊠ C7))) ≃g strongPowPi (SimpleGraph.cycleGraph 7) 4 |
| `ShannonC7.AlphaC7Quad` | `ShannonC7.QuadCoreTest.Aut2 / T10 / RepTree / BitStream / BST / SolFlat / BitStream60 / LeafSpec / Skel / KT / BucketFlat / SwTree / WinTree` | structure/inductive | private data/certificate types |
| `ShannonC7.AlphaC7Quad` | `ShannonC7.QuadCoreTest.winT_c0 ... winT_c15` | def | private def winT_c{0..15} : WinTree |
| `ShannonC7.AlphaC7Quad` | `ShannonC7.QuadCoreTest.checkSwarLeaf / checkNode / checkSubPacked / checkCspSteps_sound / checkCspBS_sound` | def/lemma | private boolean checkers and soundness lemmas |
| `ShannonC7.Pow6Lower` | `ShannonC7.d6_1109_Slice0..Slice6` | def | private def d6_1109_Slice{k} : Trie7 5 |
| `ShannonC7.Pow6Lower` | `ShannonC7.d6_1109_Trie` | def | d6_1109_Trie : Trie7 6 |
| `ShannonC7.Pow8Lower` | `ShannonC7.SepFamily` | structure | structure SepFamily {V : Type*} (G : SimpleGraph V) (ι : Type*) (sep : ι → ι → Bool) : sets : ι → Finset V; indep; separated |
| `ShannonC7.Pow8Lower` | `ShannonC7.sep7` | def | sep7 (i j : Fin 7) : Bool |
| `ShannonC7.Pow8Lower` | `ShannonC7.g5SepFamily` | def | g5SepFamily : SepFamily (strongPow C7 5) (Fin 7) sep7 |
| `ShannonC7.Pow8Lower` | `ShannonC7.g3SepFamily` | def | g3SepFamily : SepFamily (strongPow C7 3) (Fin 7) sep7 |
| `ShannonC7.Pow8Lower` | `ShannonC7.g5_B ... g5_V / g5Tries` | def | g5_* : Trie7 5; g5Tries : Fin 7 → Trie7 5 |
| `ShannonC7.Pow9Lower` | `ShannonC7.g4SepFamily` | def | g4SepFamily : SepFamily (strongPow C7 4) (Fin 7) sep7 |
| `ShannonC7.Pow9Lower` | `ShannonC7.g4_B ... g4_V / chosenBlocks9` | def | private def g4_* : Trie7 4; private chosenBlocks9 : List (Fin 7 × Fin 7) |
| `ShannonC7.Pow20Lower` | `ShannonC7.sep19` | def | sep19 (i j : Fin 19) : Bool |
| `ShannonC7.Pow20Lower` | `ShannonC7.g10aSepFamily` | def | g10aSepFamily : SepFamily (strongPow C7 5 ⊠ strongPow C7 5) (Fin 19) sep19 |
| `ShannonC7.Pow20Lower` | `ShannonC7.g5_19Tries / sg5_19Tries / g5_19SepFamily / sg5_19SepFamily / gao19Rules / g10aCard / j10Idxs / chosenBlocks20` | def | private certificate data |
| `ShannonC7.Pow15to19Lower` | `ShannonC7.sep_p0` | def | private def sep_p0 (i j : Fin 19) : Bool |
| `ShannonC7.Pow15to19Lower` | `ShannonC7.s15SepP0` | def | @[irreducible] private def s15SepP0 : SepFamily (strongPowPi C7 15) (Fin 19) sep_p0 |
| `ShannonC7.Pow15to19Lower` | `ShannonC7.c7_1SepFamily / c7_2SepFamily / g3RichSepFamily / g4ExhSepFamily / chosenBlocks16..19 / s15SepP1 / s15SepP1Prod` | def | private helper families and block lists |
| `ShannonC7.FrontierLower` | `ShannonC7.AuxPartition` | structure | AuxPartition (core : PortCore G) : Type* |
| `ShannonC7.FrontierLower` | `ShannonC7.PartGadget` | structure | PartGadget (G : SimpleGraph α) |
| `ShannonC7.FrontierLower` | `ShannonC7.AsymProfile.prodXupg1` | def | AsymProfile → AsymProfile → AsymProfile |
| `ShannonC7.FrontierLower` | `ShannonC7.AsymProfile.prodXupg2` | def | AsymProfile → AsymProfile → AsymProfile |
| `ShannonC7.FrontierLower` | `ShannonC7.PartGadget.prodStd` | def | PartGadget G → PartGadget H → PartGadget (G ⊠ H) |
| `ShannonC7.FrontierLower` | `ShannonC7.PartGadget.prodXupg1` | def | PartGadget G → PartGadget H → PartGadget (G ⊠ H) |
| `ShannonC7.FrontierLower` | `ShannonC7.PartGadget.prodXupg2` | def | PartGadget G → PartGadget H → PartGadget (G ⊠ H) |
| `ShannonC7.FrontierLower` | `ShannonC7.frontierCard` | def | frontierCard : ℕ |
| `ShannonC7.FrontierLower` | `ShannonC7.c7_lower_num` | def | c7_lower_num : ℕ := 3258822357711717 |
| `ShannonC7.FrontierLower` | `ShannonC7.c7_lower_den` | def | c7_lower_den : ℕ := 1000000000000000 |
| `ShannonC7.PortfolioLower` | `ShannonC7.AuxPartition.mapIso` | def | AuxPartition c → AuxPartition (c.mapIso e) |
| `ShannonC7.PortfolioLower` | `ShannonC7.AuxPartition.upg1FreeJ` | def | PartGadget G → PartGadget H → AuxPartition a₂' → independent J₂ → AuxPartition ... |
| `ShannonC7.PortfolioLower` | `ShannonC7.portfolioCard` | def | portfolioCard : ℕ |
| `ShannonC7.PortfolioLower` | `ShannonC7.c7_portfolio_num` | def | c7_portfolio_num : ℕ := 3258827798879807 |
| `ShannonC7.PortfolioLower` | `ShannonC7.c7_portfolio_den` | def | c7_portfolio_den : ℕ := 1000000000000000 |
| `ShannonC7.TandonDataLower` | `ShannonC7.TandonData.T5_fn` | def | StrongPowV (ZMod 7) 5 → StrongPowV (ZMod 7) 5 |
| `ShannonC7.TandonDataLower` | `ShannonC7.TandonData.T5_inv` | def | StrongPowV (ZMod 7) 5 → StrongPowV (ZMod 7) 5 |
| `ShannonC7.TandonDataLower` | `ShannonC7.TandonData.tB5` | def | Trie7 5 |
| `ShannonC7.TandonDataLower` | `ShannonC7.TandonData.tRect0` | def | Trie7 5 |
| `ShannonC7.TandonDataLower` | `ShannonC7.TandonData.Vec16` | structure | structure Vec16 where v0..v15 : Nat := 0 |
| `ShannonC7.TandonDataLower` | `ShannonC7.TandonData.Vec16.add` | def | Vec16 → Vec16 → Vec16 |
| `ShannonC7.TandonDataLower` | `ShannonC7.TandonData.dist10_16_hist` | def | List (Nat × Nat) → List (Nat × Nat) → Vec16 |
| `ShannonC7.TandonDataLower` | `ShannonC7.TandonData.rectAt` | def | Nat → Trie7 5 |
| `ShannonC7.TandonDataLower` | `ShannonC7.TandonData.inRects` | def | List (Nat × Nat) |
| `ShannonC7.TandonLower` | `ShannonC7.T5_iso` | def | strongPow C7 5 ≃g strongPow C7 5 |
| `ShannonC7.TandonLower` | `ShannonC7.T5_pi_iso` | def | strongPowPi C7 5 ≃g strongPowPi C7 5 |
| `ShannonC7.TandonLower` | `ShannonC7.baseR5` | def | Realisation Letter Letter.sep (strongPowPi C7 5) |
| `ShannonC7.TandonLower` | `ShannonC7.R10A` | def | Realisation Letter Letter.sep (strongPowPi C7 10) := s2aProd baseR5.sigma baseR5 |
| `ShannonC7.TandonLower` | `ShannonC7.s2aFam` | def | Rom_L → Realisation → Realisation → Letter → Finset (V_L × V_R) |
| `ShannonC7.TandonLower` | `ShannonC7.s2aProd` | def | Realisation G dL → Realisation G dR → Realisation G (dL + dR) |
| `ShannonC7.TandonLower` | `ShannonC7.vec16Eval` | def | Vec16 → (Nat → Nat) → Nat |
| `ShannonC7.TandonLower` | `ShannonC7.histEval` | def | List (Nat × Nat) → (Nat → Nat) → Nat |
| `ShannonC7.TandonLower` | `ShannonC7.m620Card` | def | m620Card : ℕ |
| `ShannonC7.TandonLower` | `ShannonC7.c7_lower_num_m1` | def | c7_lower_num_m1 : ℕ := 3258835618853760 |
| `ShannonC7.TandonLower` | `ShannonC7.c7_lower_den_m1` | def | c7_lower_den_m1 : ℕ := 1000000000000000 |
| `ShannonC7.J10ppDataLower` | `ShannonC7.J10ppData.ppRect0` | def | Trie7 5 |
| `ShannonC7.J10ppDataLower` | `ShannonC7.J10ppData.ppRectAt` | def | Nat → Trie7 5 |
| `ShannonC7.J10ppDataLower` | `ShannonC7.J10ppData.MTrie7` | inductive | MTrie7 : ℕ → Type \| empty \| leaf (val : ℕ) \| node c0..c6 |
| `ShannonC7.J10ppDataLower` | `ShannonC7.J10ppData.ppMTrie` | def | MTrie7 5 |
| `ShannonC7.J10ppDataLower` | `ShannonC7.J10ppData.T5_keyTrie` | def | MTrie7 5 |
| `ShannonC7.J10ppDataLower` | `ShannonC7.J10ppData.mergeSortedHist` | def | List (Nat × Nat) → List (Nat × Nat) → List (Nat × Nat) |
| `ShannonC7.J10ppDataLower` | `ShannonC7.J10ppData.histOf_pp` | def | Trie7 5 → List (Nat × Nat) |
| `ShannonC7.J10ppDataLower` | `ShannonC7.J10ppData.dist10_16_hist_pp` | def | List (Nat × Nat) → List (Nat × Nat) → Vec16 |
| `ShannonC7.ParityPeakDataLower` | `ShannonC7.ParityPeakData.T4_fn` | def | StrongPowV (ZMod 7) 5 → StrongPowV (ZMod 7) 5 |
| `ShannonC7.ParityPeakDataLower` | `ShannonC7.ParityPeakData.T4_inv` | def | StrongPowV (ZMod 7) 5 → StrongPowV (ZMod 7) 5 |
| `ShannonC7.ParityPeakDataLower` | `ShannonC7.ParityPeakData.t4B5` | def | Trie7 5 |
| `ShannonC7.ParityPeakDataLower` | `ShannonC7.ParityPeakData.t4TRect0` | def | Trie7 5 |
| `ShannonC7.ParityPeakDataLower` | `ShannonC7.ParityPeakData.d5_T4_B5_val` | def | Vec16 := ⟨0,14,25,0,320,0,...⟩ |
| `ShannonC7.ParityPeakDataLower` | `ShannonC7.ParityPeakData.rectAt` | def | Nat → Trie7 5 |
| `ShannonC7.ParityPeakDataLower` | `ShannonC7.ParityPeakData.inRects` | def | List ... |
| `ShannonC7.ParityPeakDataLower` | `ShannonC7.ParityPeakData.sig5Bool` | def | StrongPowV (ZMod 7) 5 → Bool |
| `ShannonC7.ParityPeakDataLower` | `ShannonC7.ParityPeakData.dist5_3Trie` | def | ... → Trie7 5 → Vec16 |
| `ShannonC7.ParityPeakLower` | `ShannonC7.T4_iso` | def | strongPow C7 5 ≃g strongPow C7 5 |
| `ShannonC7.ParityPeakLower` | `ShannonC7.T4_pi_iso` | def | strongPowPi C7 5 ≃g strongPowPi C7 5 |
| `ShannonC7.ParityPeakLower` | `ShannonC7.T10_T4_pi_iso` | def | strongPowPi C7 10 ≃g strongPowPi C7 10 |
| `ShannonC7.ParityPeakLower` | `ShannonC7.T15_T4_pi_iso` | def | strongPowPi C7 15 ≃g strongPowPi C7 15 |
| `ShannonC7.ParityPeakLower` | `ShannonC7.T30_T4_pi_iso` | def | strongPowPi C7 30 ≃g strongPowPi C7 30 |
| `ShannonC7.ParityPeakLower` | `ShannonC7.T45_nonunif_iso` | def | strongPowPi C7 45 ≃g strongPowPi C7 45 |
| `ShannonC7.ParityPeakLower` | `ShannonC7.T45_pp_iso` | def | strongPowPi C7 45 ≃g strongPowPi C7 45 |
| `ShannonC7.ParityPeakLower` | `ShannonC7.rectPi10_pp` | def | Nat → Nat → Finset (Fin 10 → ZMod 7) |
| `ShannonC7.ParityPeakLower` | `ShannonC7.vec16OfRects_pp` | def | ... → Vec16 |
| `ShannonC7.ParityPeakLower` | `ShannonC7.m660Card` | def | m660Card : ℕ |
| `ShannonC7.ParityPeakLower` | `ShannonC7.c7_lower_num_parity_peak` | def | c7_lower_num_parity_peak : ℕ := 3258838085571675 |
| `ShannonC7.ParityPeakLower` | `ShannonC7.c7_lower_den_parity_peak` | def | c7_lower_den_parity_peak : ℕ := 1000000000000000 |
| `ShannonC7.W2BJ10Data` | `ShannonC7.W2BJ10Data.w2bRect0` | def | Trie7 5 |
| `ShannonC7.W2BJ10Data` | `ShannonC7.W2BJ10Data.w2bRectAt` | def | Nat → Trie7 5 |
| `ShannonC7.W2BJ10Data` | `ShannonC7.W2BJ10Data.w2bMTrie` | def | MTrie7 5 |
| `ShannonC7.W2BJ10Data` | `ShannonC7.W2BJ10Data.T5_w2b_keyTrie` | def | MTrie7 5 |
| `ShannonC7.W2BJ10Data` | `ShannonC7.W2BJ10Data.histOf_w2b` | def | Trie7 5 → List (Nat × Nat) |
| `ShannonC7.W2BJ10Data` | `ShannonC7.W2BJ10Data.dist10_16_hist_w2b` | def | List (Nat × Nat) → List (Nat × Nat) → Vec16 |
| `ShannonC7.W2BJ10Data` | `ShannonC7.W2BJ10Data.c21_w2b_0_val` | def | Nat |
| `ShannonC7.W2BJ15Data` | `ShannonC7.W2BJ15Data.T0_fn` | def | StrongPowV (ZMod 7) 5 → StrongPowV (ZMod 7) 5 |
| `ShannonC7.W2BJ15Data` | `ShannonC7.W2BJ15Data.T0_inv` | def | StrongPowV (ZMod 7) 5 → StrongPowV (ZMod 7) 5 |
| `ShannonC7.W2BJ15Data` | `ShannonC7.W2BJ15Data.T0_iso` | def | strongPow C7 5 ≃g strongPow C7 5 |
| `ShannonC7.W2BJ15Data` | `ShannonC7.W2BJ15Data.g15At` | def | Nat → Trie7 5 |
| `ShannonC7.W2BJ15Data` | `ShannonC7.W2BJ15Data.j15Blocks` | def | List (Nat × Nat × Nat) |
| `ShannonC7.W2BJ15Data` | `ShannonC7.W2BJ15Data.J15_w2b` | def | Finset (Fin 15 → ZMod 7) |
| `ShannonC7.W2BJ15Data` | `ShannonC7.W2BJ15Data.J15_w2b_out` | def | Finset (Fin 15 → ZMod 7) |
| `ShannonC7.W2BJ15Data` | `ShannonC7.W2BJ15Data.J15_w2b_in` | def | Finset (Fin 15 → ZMod 7) |
| `ShannonC7.W2BJ15Data` | `ShannonC7.W2BJ15Data.d0At` | def | Nat → Vec16 |
| `ShannonC7.W2BJ15Data` | `ShannonC7.W2BJ15Data.d4At` | def | Nat → Vec16 |
| `ShannonC7.W2BLower` | `ShannonC7.rectPi10_w2b` | def | Nat → Nat → Finset (Fin 10 → ZMod 7) |
| `ShannonC7.W2BLower` | `ShannonC7.vec16OfRects_w2b` | def | ... → Vec16 |
| `ShannonC7.W2BLower` | `ShannonC7.R15_het_w2b` | def | Realisation Letter Letter.sep (strongPowPi C7 15) |
| `ShannonC7.W2BLower` | `ShannonC7.R15_Ahet_w2b` | def | Realisation Letter Letter.sep (strongPowPi C7 15) |
| `ShannonC7.W2BLower` | `ShannonC7.R30L_w2b` | def | Realisation Letter Letter.sep (strongPowPi C7 30) |
| `ShannonC7.W2BLower` | `ShannonC7.R45L_w2b` | def | Realisation Letter Letter.sep (strongPowPi C7 45) |
| `ShannonC7.W2BLower` | `ShannonC7.R15_JJ_w2b` | def | Realisation Letter Letter.sep (strongPowPi C7 15) |
| `ShannonC7.W2BLower` | `ShannonC7.m660Card_w2b` | def | m660Card_w2b : ℕ |
| `ShannonC7.W2BLower` | `ShannonC7.c7_lower_num_w2b` | def | c7_lower_num_w2b : ℕ := 3258838151461088 |
| `ShannonC7.W2BLower` | `ShannonC7.c7_lower_den_w2b` | def | c7_lower_den_w2b : ℕ := 1000000000000000 |
| `ShannonC7.S3bJ45Lower` | `ShannonC7.C21List` | def | List (Letter × Letter × Letter) |
| `ShannonC7.S3bJ45Lower` | `ShannonC7.word3Sep` | def | Letter × Letter × Letter → Letter × Letter × Letter → Bool |
| `ShannonC7.S3bJ45Lower` | `ShannonC7.c21PairwiseSep` | def | List (Letter×Letter×Letter) → Bool |
| `ShannonC7.S3bJ45Lower` | `ShannonC7.block45_c21` | def | Letter × Letter × Letter → Finset (Fin 45 → ZMod 7) |
| `ShannonC7.S3bJ45Lower` | `ShannonC7.J45_C21_raw` | def | @[irreducible] Finset (Fin 45 → ZMod 7) |
| `ShannonC7.S3bJ45Lower` | `ShannonC7.C2List_s3b` | def | List ... |
| `ShannonC7.S3bJ45Lower` | `ShannonC7.m330Card_s3b` | def | m330Card_s3b : ℕ |
| `ShannonC7.S3bJ45Lower` | `ShannonC7.c7_lower_num_s3b` | def | c7_lower_num_s3b : ℕ := 3258838602444507 |
| `ShannonC7.S3bJ45Lower` | `ShannonC7.c7_lower_den_s3b` | def | c7_lower_den_s3b : ℕ := 1000000000000000 |
| `ShannonC7.Wave18Data` | `ShannonC7.Wave18Data.T32_fn` | def | StrongPowV (ZMod 7) 5 → StrongPowV (ZMod 7) 5 |
| `ShannonC7.Wave18Data` | `ShannonC7.Wave18Data.t32B5` | def | Trie7 5 |
| `ShannonC7.Wave18Data` | `ShannonC7.Wave18Data.d5_T32_B5_val` | def | Vec16 := ⟨0,16,23,0,320,0,...⟩ |
| `ShannonC7.Wave18Data` | `ShannonC7.Wave18Data.d5_T4_B5_val` | def | Vec16 := ⟨0,14,25,0,320,0,...⟩ |
| `ShannonC7.Wave18Data` | `ShannonC7.Wave18Data.t4w2bRect0` | def | Trie7 5 |
| `ShannonC7.Wave18Data` | `ShannonC7.Wave18Data.T4_w2b_keyTrie` | def | MTrie7 5 |
| `ShannonC7.Wave18Data` | `ShannonC7.Wave18Data.histOf_w2b_t4` | def | Trie7 5 → List (Nat × Nat) |
| `ShannonC7.Wave18Data` | `ShannonC7.Wave18Data.d15JJ_444Vec` | def | Letter → Vec16 |
| `ShannonC7.Wave18Data` | `ShannonC7.Wave18Data.d15het_5532Vec` | def | Letter → Vec16 |
| `ShannonC7.Wave18Data` | `ShannonC7.Wave18Data.d15JJ_5532Vec` | def | Letter → Vec16 |
| `ShannonC7.Wave18Lower` | `ShannonC7.T32_iso` | def | strongPow C7 5 ≃g strongPow C7 5 |
| `ShannonC7.Wave18Lower` | `ShannonC7.T32_pi_iso` | def | strongPowPi C7 5 ≃g strongPowPi C7 5 |
| `ShannonC7.Wave18Lower` | `ShannonC7.T15_444_pi_iso` | def | strongPowPi C7 15 ≃g strongPowPi C7 15 |
| `ShannonC7.Wave18Lower` | `ShannonC7.T15_5532_pi_iso` | def | strongPowPi C7 15 ≃g strongPowPi C7 15 |
| `ShannonC7.Wave18Lower` | `ShannonC7.T30_w18_pi_iso` | def | strongPowPi C7 30 ≃g strongPowPi C7 30 |
| `ShannonC7.Wave18Lower` | `ShannonC7.T45_w18_pi_iso` | def | strongPowPi C7 45 ≃g strongPowPi C7 45 |
| `ShannonC7.Wave18Lower` | `ShannonC7.vec16OfRects_w2b_t4` | def | ... → Vec16 |
| `ShannonC7.Wave18Lower` | `ShannonC7.m330Card_w18` | def | m330Card_w18 : ℕ |
| `ShannonC7.Wave18Lower` | `ShannonC7.c7_lower_num_w18` | def | c7_lower_num_w18 : ℕ := 3258838605574037 |
| `ShannonC7.Wave18Lower` | `ShannonC7.c7_lower_den_w18` | def | c7_lower_den_w18 : ℕ := 1000000000000000 |
| `ShannonC7.Wave20Lower` | `ShannonC7.T15_4432_pi_iso` | def | strongPowPi C7 15 ≃g strongPowPi C7 15 |
| `ShannonC7.Wave20Lower` | `ShannonC7.T30_w20_pi_iso` | def | strongPowPi C7 30 ≃g strongPowPi C7 30 |
| `ShannonC7.Wave20Lower` | `ShannonC7.d15JJ_4432Vec` | def | Letter → Vec16 |
| `ShannonC7.Wave20Lower` | `ShannonC7.dot.../ d15_JJ_4432_B_val` | def | Vec16 values d15_JJ_4432_{B,O,H,V,N,A,D}_val |
| `ShannonC7.Wave20Lower` | `ShannonC7.m330Card_w20` | def | m330Card_w20 : ℕ |
| `ShannonC7.Wave20Lower` | `ShannonC7.c7_lower_num_w20` | def | c7_lower_num_w20 : ℕ := 3258838605588745 |
| `ShannonC7.Wave20Lower` | `ShannonC7.c7_lower_den_w20` | def | c7_lower_den_w20 : ℕ := 1000000000000000 |
| `ShannonC7.Wave21Lower` | `ShannonC7.shuffle30_iso` | def | ((strongPowPi C7 10 ⊠ strongPowPi C7 10) ⊠ (strongPowPi C7 5 ⊠ strongPowPi C7 5)) ≃g ((strongPowPi C7 10 ⊠ strongPowPi C7 5) ⊠ (strongPowPi C7 10 ⊠ strongPowPi C7 5)) |
| `ShannonC7.Wave21Lower` | `ShannonC7.crossBlock30_w21_iso` | def | strongPowPi C7 30 ≃g strongPowPi C7 30 |
| `ShannonC7.Wave21Lower` | `ShannonC7.block30_c21_w21` | def | Letter × Letter × Letter → Finset (Fin 30 → ZMod 7) |
| `ShannonC7.Wave21Lower` | `ShannonC7.m330Card_w21` | def | m330Card_w21 : ℕ |
| `ShannonC7.Wave21Lower` | `ShannonC7.c7_lower_num_w21` | def | c7_lower_num_w21 : ℕ := 3258838752429883 |
| `ShannonC7.Wave21Lower` | `ShannonC7.c7_lower_den_w21` | def | c7_lower_den_w21 : ℕ := 1000000000000000 |
| `ShannonC7.Wave22Lower` | `ShannonC7.swap55_iso` | def | (strongPowPi C7 5 ⊠ strongPowPi C7 5) ≃g (strongPowPi C7 5 ⊠ strongPowPi C7 5) |
| `ShannonC7.Wave22Lower` | `ShannonC7.T10_swap_T5_pi_iso` | def | strongPowPi C7 10 ≃g strongPowPi C7 10 |
| `ShannonC7.Wave22Lower` | `ShannonC7.T15_5532_swap_pi_iso` | def | strongPowPi C7 15 ≃g strongPowPi C7 15 |
| `ShannonC7.Wave22Lower` | `ShannonC7.T45_w22_pi_iso` | def | strongPowPi C7 45 ≃g strongPowPi C7 45 |
| `ShannonC7.Wave22Lower` | `ShannonC7.v_w2b_out_swap_0` | def | Vec16 |
| `ShannonC7.Wave22Lower` | `ShannonC7.m330Card_w22` | def | m330Card_w22 : ℕ |
| `ShannonC7.Wave22Lower` | `ShannonC7.c7_lower_num_w22` | def | c7_lower_num_w22 : ℕ := 3258838754499826 |
| `ShannonC7.Wave22Lower` | `ShannonC7.c7_lower_den_w22` | def | c7_lower_den_w22 : ℕ := 1000000000000000 |
| `ShannonC7.Wave23Lower` | `ShannonC7.crossBlock30_w23_iso` | def | (strongPowPi C7 10 ⊠ strongPowPi C7 10) ⊠ strongPowPi C7 10 ≃g strongPowPi C7 30 |
| `ShannonC7.Wave23Lower` | `ShannonC7.block30_c21_w23` | def | Letter × Letter × Letter → Finset (Fin 30 → ZMod 7) |
| `ShannonC7.Wave23Lower` | `ShannonC7.T30_w23_pi_iso` | def | strongPowPi C7 30 ≃g strongPowPi C7 30 |
| `ShannonC7.Wave23Lower` | `ShannonC7.T45_w23_pi_iso` | def | strongPowPi C7 45 ≃g strongPowPi C7 45 |
| `ShannonC7.Wave23Lower` | `ShannonC7.block45_c21_w23` | def | Letter × Letter × Letter → Finset (Fin 45 → ZMod 7) |
| `ShannonC7.Wave23Lower` | `ShannonC7.m330Card_w23` | def | m330Card_w23 : ℕ |
| `ShannonC7.Wave23Lower` | `ShannonC7.c7_lower_num_w23` | def | c7_lower_num_w23 : ℕ := 3258838754551849 |
| `ShannonC7.Wave23Lower` | `ShannonC7.c7_lower_den_w23` | def | c7_lower_den_w23 : ℕ := 1000000000000000 |
| `ShannonC7.Wave24Lower` | `ShannonC7.R20L_w24` | def | Realisation Letter Letter.sep (strongPowPi C7 20) := s2aProd R10A R10A.sigma |
| `ShannonC7.Wave24Lower` | `ShannonC7.R45L_w24` | def | Realisation Letter Letter.sep (strongPowPi C7 45) := s2aProd R30L_w24 R15_Ahet_w2b.sigma |
| `ShannonC7.Wave24Lower` | `ShannonC7.T20_w24_pi_iso` | def | strongPowPi C7 20 ≃g strongPowPi C7 20 |
| `ShannonC7.Wave24Lower` | `ShannonC7.block20_c2_w24` | def | Letter × Letter → Finset (Fin 20 → ZMod 7) |
| `ShannonC7.Wave24Lower` | `ShannonC7.T30_c21_w24_pi_iso` | def | strongPowPi C7 30 ≃g strongPowPi C7 30 |
| `ShannonC7.Wave24Lower` | `ShannonC7.block30_c21_w24` | def | Letter × Letter × Letter → Finset (Fin 30 → ZMod 7) |
| `ShannonC7.Wave24Lower` | `ShannonC7.T30_w24_444_pi_iso` | def | strongPowPi C7 30 ≃g strongPowPi C7 30 |
| `ShannonC7.Wave24Lower` | `ShannonC7.T45_w24_pi_iso` | def | strongPowPi C7 45 ≃g strongPowPi C7 45 |
| `ShannonC7.Wave24Lower` | `ShannonC7.m330Card_w24` | def | m330Card_w24 : ℕ |
| `ShannonC7.Wave24Lower` | `ShannonC7.c7_lower_num_w24` | def | c7_lower_num_w24 : ℕ := 3258839177505738 |
| `ShannonC7.Wave24Lower` | `ShannonC7.c7_lower_den_w24` | def | c7_lower_den_w24 : ℕ := 1000000000000000 |
| `ShannonC7.Wave25Lower` | `ShannonC7.block45_c21_w25` | def | Letter × Letter × Letter → Finset (Fin 45 → ZMod 7) |
| `ShannonC7.Wave25Lower` | `ShannonC7.m330Card_w25` | def | m330Card_w25 : ℕ |
| `ShannonC7.Wave25Lower` | `ShannonC7.c7_lower_num_w25` | def | c7_lower_num_w25 : ℕ := 3258839180620259 |
| `ShannonC7.Wave25Lower` | `ShannonC7.c7_lower_den_w25` | def | c7_lower_den_w25 : ℕ := 1000000000000000 |
| `ShannonC7.Wave26Lower` | `ShannonC7.Vec4` | structure | private structure Vec4 where v0 v1 v2 v3 : ℕ (deriving DecidableEq) |
| `ShannonC7.Wave26Lower` | `ShannonC7.Vec4.conv` | def | Vec4 → Vec4 → Vec4 |
| `ShannonC7.Wave26Lower` | `ShannonC7.Vec4.eval` | def | Vec4 → (ℕ → ℕ) → ℕ |
| `ShannonC7.Wave26Lower` | `ShannonC7.sigR` | def | Realisation G d → (Fin d → ZMod 7) → ℕ |
| `ShannonC7.Wave26Lower` | `ShannonC7.blockC21` | def | Realisation → Realisation → Realisation → isos → Letter×Letter×Letter → Finset (Fin d → ZMod 7) |
| `ShannonC7.Wave26Lower` | `ShannonC7.R20_p` | def | Realisation Letter Letter.sep (strongPowPi C7 20) |
| `ShannonC7.Wave26Lower` | `ShannonC7.R40_w26` | def | Realisation Letter Letter.sep (strongPowPi C7 40) |
| `ShannonC7.Wave26Lower` | `ShannonC7.R55_w26` | def | Realisation Letter Letter.sep (strongPowPi C7 55) |
| `ShannonC7.Wave26Lower` | `ShannonC7.R75_w26` | def | Realisation Letter Letter.sep (strongPowPi C7 75) |
| `ShannonC7.Wave26Lower` | `ShannonC7.m340Card_w26` | def | m340Card_w26 : ℕ |
| `ShannonC7.Wave26Lower` | `ShannonC7.c7_lower_num_w26` | def | c7_lower_num_w26 : ℕ := 3258840066218353 |
| `ShannonC7.Wave26Lower` | `ShannonC7.c7_lower_den_w26` | def | c7_lower_den_w26 : ℕ := 1000000000000000 |
| `ShannonC7.ConicSubmultCollapse` | `ShannonC7.Z_E2` | def | Z_E2 : Fin 2 → Fin 2 → ℝ := !![(1 : ℝ), -1; -1, 1] |
| `ShannonC7.ConicSubmultCollapse` | `ShannonC7.IsCopositiveMatrix` | def | IsCopositiveMatrix {V : Type*} [Fintype V] (M : Matrix V V ℝ) : Prop := ∀ x : V → ℝ, (∀ i : V, 0 ≤ x i) → 0 ≤ star x ⬝ᵥ M.mulVec x |
| `ShannonC7.ConicSubmultCollapse` | `ShannonC7.IsCopositiveFn` | def | IsCopositiveFn {n : ℕ} (M : Fin n → Fin n → ℝ) : Prop := ∀ x : Fin n → ℝ, (∀ i : Fin n, 0 ≤ x i) → 0 ≤ ∑ i : Fin n, ∑ j : Fin n, x i * M i j * x j |
| `ShannonC7.ConicSubmultCollapse` | `ShannonC7.symmPart` | def | symmPart {n : ℕ} (B : Fin n → Fin n → ℝ) : Matrix (Fin n) (Fin n) ℝ := Matrix.of fun i j => (B i j + B j i) / 2 |
| `ShannonC7.ConicSubmultCollapse` | `ShannonC7.TensorClosedCopositiveFamily` | structure | fields: mem : ∀ n : ℕ, Matrix (Fin n) (Fin n) ℝ → Prop; symm; copositive; ze2_mem : mem 2 (Matrix.of Z_E2); tensor_closed : mem n B → IsCopositiveMatrix (Matrix.of Z_E2 ⊗ₖ B) |
| `ShannonC7.ConicSubmultCollapse` | `ShannonC7.A3` | def | A3 : Fin 3 → Fin 3 → ℝ := !![(1 : ℝ), -1, 1; -1, 1, 1; 1, 1, 1] |
| `ShannonC7.ConicSubmultCollapse` | `ShannonC7.IsCopositivePower` | def | IsCopositivePower {V : Type*} [Fintype V] (M : Matrix V V ℝ) (k : ℕ) : Prop := ∀ w : (Fin k → V) → ℝ, (∀ s, 0 ≤ w s) → 0 ≤ ∑ s, ∑ t, w s * (∏ p : Fin k, M (s p) (t p)) * w t |
| `ShannonC7.ConicSubmultCollapse` | `ShannonC7.symmPartMatrix` | def | symmPartMatrix {V : Type*} (M : Matrix V V ℝ) : Matrix V V ℝ := Matrix.of fun i j => (M i j + M j i) / 2 |
| `ShannonC7.HigherOrderPartitionRank` | `ShannonC7.IsCliqueTensor` | structure | IsCliqueTensor (G : SimpleGraph V) (m : ℕ) (T : (Fin m → V) → F) : Prop, fields diag_ne_zero : ∀ u, T (fun _ => u) ≠ 0; nonclique_zero : ¬ G.IsClique (Set.range v) → T v = 0 |
| `ShannonC7.HigherOrderPartitionRank` | `ShannonC7.DependsOnlyOn` | def | DependsOnlyOn (S : Finset (Fin m)) (f : (Fin m → V) → F) : Prop := ∀ x y, (∀ i ∈ S, x i = y i) → f x = f y |
| `ShannonC7.HigherOrderPartitionRank` | `ShannonC7.IsPartitionRankOne` | def | IsPartitionRankOne m P := ∃ A f g, A.Nonempty ∧ Aᶜ.Nonempty ∧ DependsOnlyOn A f ∧ DependsOnlyOn Aᶜ g ∧ ∀ v, P v = f v * g v |
| `ShannonC7.HigherOrderPartitionRank` | `ShannonC7.HasPartitionRankLe` | def | HasPartitionRankLe m T k := ∃ P : Fin k → (Fin m → V) → F, (∀ r, IsPartitionRankOne m (P r)) ∧ ∀ v, T v = ∑ r, P r v |
| `ShannonC7.HigherOrderPartitionRank` | `ShannonC7.IsSliceRankOne` | def | IsSliceRankOne m P := ∃ i₀ a B, DependsOnlyOn ({i₀}ᶜ) B ∧ ∀ v, P v = a (v i₀) * B v |
| `ShannonC7.HigherOrderPartitionRank` | `ShannonC7.HasSliceRankLe` | def | HasSliceRankLe m T k := ∃ P : Fin k → (Fin m → V) → F, (∀ r, IsSliceRankOne m (P r)) ∧ ∀ v, T v = ∑ r, P r v |
| `ShannonC7.SheafAndSFTBarriers` | `ShannonC7.OctZ` | structure | structure OctZ where c0 c1 c2 c3 c4 c5 c6 c7 : ℤ; deriving DecidableEq |
| `ShannonC7.SheafAndSFTBarriers` | `ShannonC7.octZero, octBasis, octAdd, octConj, octMul` | def | OctZ operations: octZero : OctZ; octBasis (i : Fin 8) (s : ℤ := 1) : OctZ; octAdd/octConj/octMul : OctZ → OctZ (→ OctZ) |
| `ShannonC7.SheafAndSFTBarriers` | `ShannonC7.octX, ShannonC7.octGram` | def | octX : Fin 3 → Fin 2 → OctZ; octGram (i j : Fin 3) : OctZ := octMul (octX i 0) (octConj (octX j 0)) + octMul (octX i 1) (octConj (octX j 1)) |
| `ShannonC7.SheafAndSFTBarriers` | `ShannonC7.IsSepClique` | def | IsSepClique (sep : α → α → Prop) (S : Finset α) : Prop := ∀ a ∈ S, ∀ b ∈ S, a ≠ b → sep a b |
| `ShannonC7.SheafAndSFTBarriers` | `ShannonC7.indepWeight` | def | noncomputable def indepWeight [Fintype α] (sep : α → α → Prop) (w : α → ℝ) : ℝ := sSup {x \| ∃ S : Finset α, IsSepClique sep S ∧ x = ∑ a ∈ S, w a} |
| `ShannonC7.SheafAndSFTBarriers` | `ShannonC7.TwoStateDelayedSFT` | structure | structure TwoStateDelayedSFT (α : Type*) (sep : α → α → Prop) where active : Fin 2 → α → Fin 2 → Bool; diag_sep; offdiag_merge; offdiag_acyclic |
| `ShannonC7.SheafAndSFTBarriers` | `ShannonC7.TwoStateDelayedSFT.weightMatrix` | def | TwoStateDelayedSFT.weightMatrix (sft) (w : α → ℝ) : Matrix (Fin 2) (Fin 2) ℝ := Matrix.of fun p q => ∑ a : α, if sft.active p a q = true then w a else 0 |
| `ShannonC7.SlicePotentialBarrier` | `ShannonC7.SliceCompat` | def | SliceCompat (G : SimpleGraph α) (S S' : Finset α) : Prop := Disjoint S S' ∧ G.IsIndepSet ((S : Set α) ∪ (S' : Set α)) |
| `ShannonC7.SlicePotentialBarrier` | `ShannonC7.halfCardPotential` | def | noncomputable def halfCardPotential {α : Type*} (p : ℕ) : Fin p → Finset α → ℝ := fun _ S => (S.card : ℝ) / 2 |
| `ShannonC7.UniversalSOSAndTensorBarriers` | `ShannonC7.boxFinset` | def | boxFinset {k : ℕ} (u : Fin k → ZMod 7) : Finset (Fin k → ZMod 7) — the 2^k-box {u + {0,1}^k} in ZMod 7^k |
| `ShannonC7.UniversalSOSAndTensorBarriers` | `ShannonC7.IsTier1aFeasible` | structure | IsTier1aFeasible (k : ℕ) (M : Matrix (Fin k → ZMod 7) (Fin k → ZMod 7) ℝ) : Prop with fields psd : M.PosSemidef; nonneg : ∀ w v, 0 ≤ M w v; diag_one : ∀ w, M w w = 1; adj_zero : ∀ w v, (strongPowPi C7 k).Adj w v → M w v = 0; box_le : ∀ w u, ∑ v ∈ boxFinset … |
| `ShannonC7.UniversalSOSAndTensorBarriers` | `ShannonC7.tier1aObj` | def | noncomputable def tier1aObj (k : ℕ) (M) : ℝ := (∑ w, ∑ v, M w v) / 7^k |
| `ShannonC7.UniversalSOSAndTensorBarriers` | `ShannonC7.splitFinEquiv` | def | splitFinEquiv (a b : ℕ) : (Fin (a+b) → ZMod 7) ≃ (Fin a → ZMod 7) × (Fin b → ZMod 7) |
| `ShannonC7.UniversalSOSAndTensorBarriers` | `ShannonC7.kronC7` | def | noncomputable def kronC7 {a b} (M : Matrix (Fin a → ZMod 7) ...) (N : Matrix (Fin b → ZMod 7) ...) : Matrix (Fin (a+b) → ZMod 7) ... := Matrix.submatrix (M ⊗ₖ N) (splitFinEquiv a b) (splitFinEquiv a b) |
| `ShannonC7.UniversalSOSAndTensorBarriers` | `ShannonC7.QcZ, qcZAdd, qcZSmul, qcZMul16, qcZEval, qcZLo10, qcZHi10` | def | QcZ structure (a b d : ℤ) representing a + b*c + d*c^2 with c = cos(π/7); qcZEval x c = a + b*c + d*c^2; qcZMul16 multiplies with scaling 16 using the cubic 8c^3 = 4c^2 + 4c - 1; qcZLo10/qcZHi10 give integer lower/upper bounds on 10^10 * qcZEval |
| `ShannonC7.UniversalSOSAndTensorBarriers` | `ShannonC7.M4` | def | noncomputable def M4 : Matrix (Fin 4 → ZMod 7) (Fin 4 → ZMod 7) ℝ := Matrix.of fun u v => ∑ ξ, (qcZEval (weight4 (orb1 (ξ 0)) ... ) (Real.cos (Real.pi/7)) / 52437840) * Real.cos ((∑ j, ang (ξ j) (u j)) - (∑ j, ang (ξ j) (v j))) |
| `ShannonC7.UniversalSOSAndTensorBarriers` | `ShannonC7.HasBoolPolyDegreeLe` | def | HasBoolPolyDegreeLe (m d : ℕ) (T : (Fin m → V) → F) : Prop := ∃ N P : Fin N → (Fin m → V) → F, (∀ r, ∃ S, S.card ≤ d ∧ DependsOnlyOn S (P r)) ∧ ∀ v, T v = ∑ r, P r v |
| `ShannonC7.UniversalSOSAndTensorBarriers` | `ShannonC7.cwTensor` | def | cwTensor (F) [Zero F] [One F] (q : ℕ) (v : Fin 3 → Fin (q+2)) : F — 0/1 tensor with the six defining patterns for Coppersmith-Winograd CW_q |
| `ShannonC7.UniversalSOSAndTensorBarriers` | `ShannonC7.IsMultilinearRestriction` | def | IsMultilinearRestriction (m : ℕ) (T : (Fin m → V) → F) (R : (Fin m → W) → F) : Prop := ∃ A : Fin m → V → W → F, ∀ v, T v = ∑ w, (∏ i, A i (v i) (w i)) * R w |
| `ShannonC7.MinrankLower` | `ShannonC7.pullGraph, ShannonC7.pullGraphIso` | def | pullGraph (e : V ≃ W) (H : SimpleGraph W) : SimpleGraph V; pullGraphIso e H : pullGraph e H ≃g H |
| `ShannonC7.MinrankLower` | `ShannonC7.strongPowPi2IsoProd` | def | strongPowPi2IsoProd (G : SimpleGraph V) : strongPowPi G 2 ≃g (G ⊠ G) |
| `ShannonC7.MinrankLower` | `ShannonC7.fin49EquivProd7, ShannonC7.fin343EquivPi3` | def | fin49EquivProd7 : Fin 49 ≃ Fin 7 × Fin 7; fin343EquivPi3 : Fin 343 ≃ (Fin 3 → Fin 7) |
| `ShannonC7.MinrankLower` | `ShannonC7.c7NonAdjCoord, c7Pow2NonAdjNat, c7Pow3NonAdjNat` | def | c7NonAdjCoord (a b : ℕ) : Bool; c7Pow2NonAdjNat (x y : ℕ) : Bool; c7Pow3NonAdjNat (x y : ℕ) : Bool |
| `ShannonC7.MinrankLower` | `ShannonC7.Node8, Tree512` | def | structure Node8 (α : Type) with 8 fields; get8Fin/set8Fin/get8/set8/map8; abbrev Tree512 (α : Type) := Node8 (Node8 (Node8 α)); get512/set512/map512 |
| `ShannonC7.MinrankLower` | `ShannonC7.RowState, SacState` | structure | structure RowState where uZ uNZ vZ vNZ : ℕ (deriving DecidableEq); abbrev SacState := Tree512 RowState |
| `ShannonC7.MinrankLower` | `ShannonC7.ContraStep, UnitStep, SacTrace` | inductive | ContraStep \| diagEmpty (wi) \| neContra (wi wj c0); UnitStep \| diagUnit \| neForceV0 \| neForceU0 \| neForceBoth1; SacTrace \| contra s \| block (units : List UnitStep) (next) \| shave (isU : Bool) (wi c0 : ℕ) (testZero : Bool) (branch rest) |
| `ShannonC7.MinrankLower` | `ShannonC7.allLt, hasBit, candMask, checkInit, initState, verifyContra, applyUnit, applyUnits, setBitRow, verifyTraceAux, verifyTrace` | def | Boolean verifier functions over ℕ bitmasks and Tree512 state: allLt n p, hasBit x c, candMask allMask uZ vZ, checkInit n_rem m initMasks nonadjI, initState initMasks, verifyContra r n_rem allMask nonadj st s, applyUnit r n_rem allMask nonadj st u, applyUnit… |
| `ShannonC7.MinrankLower` | `ShannonC7.k2ITree, k2RemTree, k2InitMasks, k2Trace, k3ITree, k3RemTree, k3InitMasks, k3Trace` | def | (private) Tree512 Nat trees and SacTrace data: k2* for rank-11 refutation on Fin 49; k3* for rank-34 refutation on Fin 343. |
| `ShannonC7.TrieVerifier` | `ShannonC7.Trie7` | inductive | inductive Trie7 : ℕ → Type \| empty {d} \| leaf : Trie7 0 \| node {d} (c0 c1 c2 c3 c4 c5 c6 : Trie7 d) : Trie7 (d+1) |
| `ShannonC7.TrieVerifier` | `ShannonC7.Trie7.child` | def | child : Trie7 (d+1) → ZMod 7 → Trie7 d |
| `ShannonC7.TrieVerifier` | `ShannonC7.Trie7.mem` | def | mem : Trie7 d → StrongPowV (ZMod 7) d → Prop |
| `ShannonC7.TrieVerifier` | `ShannonC7.Trie7.memBool` | def | memBool : Trie7 d → StrongPowV (ZMod 7) d → Bool |
| `ShannonC7.TrieVerifier` | `ShannonC7.Trie7.toFinset` | def | toFinset (t : Trie7 d) : Finset (StrongPowV (ZMod 7) d) := Finset.univ.filter (fun x => t.memBool x = true) |
| `ShannonC7.TrieVerifier` | `ShannonC7.Trie7.card` | def | card : Trie7 d → ℕ |
| `ShannonC7.TrieVerifier` | `ShannonC7.Trie7.disjoint` | def | disjoint : Trie7 d → Trie7 d → Bool |
| `ShannonC7.TrieVerifier` | `ShannonC7.Trie7.isIndep` | def | isIndep : Trie7 d → Bool |
| `ShannonC7.TrieVerifier` | `ShannonC7.Trie7.isSubset` | def | isSubset : Trie7 d → Trie7 d → Bool |
| `ShannonC7.TrieVerifier` | `ShannonC7.Trie7.closeBool` | def | closeBool : StrongPowV (ZMod 7) d → StrongPowV (ZMod 7) d → Bool |
| `ShannonC7.TrieVerifier` | `ShannonC7.Trie7.inClosedNbr` | def | inClosedNbr : Trie7 d → StrongPowV (ZMod 7) d → Bool |
| `ShannonC7.TrieVerifier` | `ShannonC7.Trie7.closedNbrCount` | def | closedNbrCount : Trie7 d → StrongPowV (ZMod 7) d → ℕ |
| `ShannonC7.TrieVerifier` | `ShannonC7.Trie7.allWords` | def | allWords : (StrongPowV (ZMod 7) d → Bool) → Trie7 d → Bool |
| `ShannonC7.TrieVerifier` | `ShannonC7.Trie7.countIf` | def | countIf : (StrongPowV (ZMod 7) d → Bool) → Trie7 d → ℕ |
| `ShannonC7.TrieVerifier` | `ShannonC7.Trie7.disjointCommonNbr` | def | disjointCommonNbr (p0 p1 x : Trie7 d) : Bool := x.allWords (fun w => !(p0.inClosedNbr w && p1.inClosedNbr w)) |
| `ShannonC7.TrieVerifier` | `ShannonC7.Trie7.countOutside` | def | countOutside (p0 p1 x : Trie7 d) : ℕ := x.countIf (fun w => !p0.inClosedNbr w && !p1.inClosedNbr w) |
| `ShannonC7.ValidTuple` | `ShannonC7.Profile` | structure | structure Profile where a b c d : ℕ; hba : b ≤ a; hdc : d ≤ c |
| `ShannonC7.ValidTuple` | `ShannonC7.Profile.star` | def | Profile.star p q : Profile with a := (p.a-p.b)*(q.a-q.b)+p.c*q.b+p.b*q.c; b := p.d*q.b+p.b*q.d; c := p.c*q.c; d := p.d*q.d+(p.c-p.d)*(q.c-q.d) |
| `ShannonC7.ValidTuple` | `ShannonC7.ValidTuple` | structure | structure ValidTuple (G : SimpleGraph V) where I S : Finset V; f0 f1 : V → V; X : Finset V; indep_I; sub_S : S ⊆ I; self_mem; priv0; priv1; indep_P0; indep_P1; indep_X; disj_nbr |
| `ShannonC7.ValidTuple` | `ShannonC7.ValidTuple.profile` | def | profile τ : Profile := (I.card, S.card, X.card, O.card) |
| `ShannonC7.ValidTuple` | `ShannonC7.ValidTuple.congr` | def | congr (e : G ≃g H) (τ : ValidTuple G) : ValidTuple H |
| `ShannonC7.ValidTuple` | `ShannonC7.ValidTuple.star` | def | star (τ₁ : ValidTuple G₁) (τ₂ : ValidTuple G₂) : ValidTuple (G₁ ⊠ G₂) |
| `ShannonC7.ValidTuple` | `ShannonC7.SplitTree` | inductive | inductive SplitTree : ℕ → Type \| leaf : SplitTree 1 \| sq {k} (t : SplitTree k) : SplitTree (k+k) \| node {k₁ k₂} (left : SplitTree k₁) (right : SplitTree k₂) : SplitTree (k₁+k₂) |
| `ShannonC7.ValidTuple` | `ShannonC7.SplitTree.evalProfile` | def | evalProfile (p : Profile) : SplitTree k → Profile |
| `ShannonC7.ValidTuple` | `ShannonC7.ValidTuple.evalTree` | def | evalTree τ t : ValidTuple (strongPow G (m*k)) |
| `ShannonC7.ValidTuple` | `ShannonC7.ValidTuple.ofTrie7` | def | ofTrie7 (tI tP0 tP1 tX : Trie7 d) (ports : List (PortEntry d)) (hI hP0 hP1 hX : isIndep = true) (hnodup) (hports) (hcardP0) ... : ValidTuple (strongPow C7 d) |
| `ShannonC7.ValidTuple` | `ShannonC7.gaoBaseProfile` | def | gaoBaseProfile : Profile := ⟨367, 8, 367, 321⟩ |
| `ShannonC7.ValidTuple` | `ShannonC7.bpzBaseProfile` | def | bpzBaseProfile : Profile := ⟨367, 8, 367, 322⟩ |
| `ShannonC7.ValidTuple` | `ShannonC7.d323BaseProfile` | def | d323BaseProfile : Profile := ⟨367, 8, 367, 323⟩ |
| `ShannonC7.ValidTuple` | `ShannonC7.baseTuple5D` | def | baseTuple5D : ValidTuple (strongPow C7 5) |
| `ShannonC7.ValidTuple` | `ShannonC7.baseX` | def | baseX : Finset (StrongPowV (ZMod 7) 5) |
| `ShannonC7.HeteroLayered` | `ShannonC7.PortCore` | structure | structure PortCore (G : SimpleGraph V) where I S : Finset V; f0 f1 : V → V; indep_I; S_sub_I; priv0; priv1; indep_P0; indep_P1 |
| `ShannonC7.HeteroLayered` | `ShannonC7.AuxCode` | structure | structure AuxCode (core : PortCore G) where X : Finset V; indep_X; disj_nbr : ∀ x ∈ X, ¬(core.inP0Nbr x ∧ core.inP1Nbr x) |
| `ShannonC7.HeteroLayered` | `ShannonC7.AsymProfile` | structure | structure AsymProfile where a b c d h v : ℕ; hba : b ≤ a; hdhv : d+h+v=c |
| `ShannonC7.HeteroLayered` | `ShannonC7.HeteroGadget` | structure | structure HeteroGadget (G : SimpleGraph V) where core : PortCore G; aux : AuxCode core |
| `ShannonC7.HeteroLayered` | `ShannonC7.HeteroGadget.asymProfile` | def | HeteroGadget.asymProfile (g : HeteroGadget G) : AsymProfile |
| `ShannonC7.HeteroLayered` | `ShannonC7.HeteroTree` | inductive | inductive HeteroTree (n : ℕ) \| leaf (idx : Fin n) \| flip (t) \| prod (left right) |
| `ShannonC7.HeteroLayered` | `ShannonC7.HeteroOp` | inductive | inductive HeteroOp (n : ℕ) \| base (idx : Fin n) \| flip (i : ℕ) \| prod (i j : ℕ) \| prodAligned (i j : ℕ) |
| `ShannonC7.HeteroLayered` | `ShannonC7.HeteroDAG` | namespace | namespace HeteroDAG; Realizable G (d, p) : Prop; eval bases ops : Option (ℕ × AsymProfile) |
| `ShannonC7.HeteroLayered` | `ShannonC7.PortSystem` | structure | structure PortSystem (G : SimpleGraph V) (ι : Type*) where I S X : Finset V; port : ι → V → V; indep_I; S_sub_I; priv; ... |
| `ShannonC7.HeteroLayered` | `ShannonC7.LayeredProfile` | structure | structure LayeredProfile where outer : AsymProfile; bX e dY hY vY pY : ℕ; hbXd : bX ≤ outer.d; hYsum : dY+hY+vY=e |
| `ShannonC7.HeteroLayered` | `ShannonC7.LayeredTuple` | structure | structure LayeredTuple (G : SimpleGraph V) where outer : HeteroGadget G; intCore : PortCore G; intCore_I : intCore.I = outer.aux.X; intCore_P0_outside; intCore_P1_outside; intAux : AuxCode intCore; intAux_outer |
| `ShannonC7.HeteroLayered` | `ShannonC7.baseHetero5D` | def | baseHetero5D : HeteroGadget (strongPow C7 5) := baseTuple5D.toHeteroGadget |
| `ShannonC7.HeteroLayered` | `ShannonC7.PortCore.ofTrie7` | def | PortCore.ofTrie7 (tI tP0 tP1 : Trie7 d) (ports : List (StrongPowV (ZMod 7) d × _ × _)) ... : PortCore (strongPow C7 d) |
| `ShannonC7.HeteroLayered` | `ShannonC7.AuxCode.ofTrie7` | def | AuxCode.ofTrie7 (hcard0) (hcard1) (tX : Trie7 d) (hX) (hdisj) : AuxCode (PortCore.ofTrie7 ...) |
| `ShannonC7.HeteroLayered` | `ShannonC7.HeteroGadget.ofTrie7_asymProfile` | theorem | HeteroGadget.ofTrie7_asymProfile ... : (HeteroGadget.ofTrie7 ...).asymProfile = {a=tI.card, b=ports.length, c=tX.card, d=tX.countOutside ..., h=..., v=...} |
| `ShannonC7.HeteroLayered` | `ShannonC7.LayeredTuple.ofTrie7_layeredProfile` | theorem | LayeredTuple.ofTrie7_layeredProfile ... : (LayeredTuple.ofTrie7 ...).layeredProfile = ... |
| `ShannonC7.LayeredSubstLower` | `ShannonC7.Sep` | def | Sep G P Q := ∀ x ∈ P, ∀ y ∈ Q, ¬(x = y ∨ G.Adj x y) |
| `ShannonC7.LayeredSubstLower` | `ShannonC7.Realisation` | structure | structure Realisation (A) [Fintype A] (sep : A → A → Bool) (G : SimpleGraph V) where P : A → Finset V; hindep : ∀ a, IsIndepSet (P a); hsep : ∀ a b, sep a b = true → Sep G (P a) (P b) |
| `ShannonC7.LayeredSubstLower` | `ShannonC7.Realisation.w` | def | Realisation.w R a := (R.P a).card |
| `ShannonC7.LayeredSubstLower` | `ShannonC7.Subst` | structure | structure Subst (A) [Fintype A] (sep : A → A → Bool) (q : ℕ) where T : A → Finset (Fin q → A); hin; hcross |
| `ShannonC7.LayeredSubstLower` | `ShannonC7.Code` | structure | structure Code (A) [Fintype A] (sep : A → A → Bool) (r : ℕ) where C : Finset (Fin r → A); hsep |
| `ShannonC7.LayeredSubstLower` | `ShannonC7.Letter` | inductive | inductive Letter \| B \| N \| A \| D \| O \| H \| V |
| `ShannonC7.LayeredSubstLower` | `ShannonC7.Letter.sep` | def | Letter.sep : Letter → Letter → Bool |
| `ShannonC7.LayeredSubstLower` | `ShannonC7.Letter.sigma` | def | Letter.sigma : Letter ≃ Letter |
| `ShannonC7.LayeredSubstLower` | `ShannonC7.T2aList / S2a / T3bList / S3b / C4aList / K4a` | def | T2aList : Letter → List (Fin 2 → Letter); S2a := Subst.ofLists T2aList T2a_ok; T3bList; S3b; C4aList; K4a := Code.ofList C4aList C4a_ok |
| `ShannonC7.LayeredSubstLower` | `ShannonC7.multiWordSet` | def | multiWordSet e R x : Finset ((i : Fin q) → Fin (e i) → V) |
| `ShannonC7.LayeredSubstLower` | `ShannonC7.multiSubstSet` | def | multiSubstSet e R S a : Finset ((i : Fin q) → Fin (e i) → V) |
| `ShannonC7.LayeredSubstLower` | `ShannonC7.multiCodeSet` | def | multiCodeSet e R K : Finset ((i : Fin r) → Fin (e i) → V) |
| `ShannonC7.LayeredSubstLower` | `ShannonC7.HetLeftInput` | structure | structure HetLeftInput (R_L : Realisation Letter Letter.sep G_L) where J0_N J0_D J0_A JH_out JH_in JV_out JV_in : Finset V_L; independence/separation fields |
| `ShannonC7.LayeredSubstLower` | `ShannonC7.Realisation.hetGao` | def | Realisation.hetGao R_L R_R inp : Realisation Letter Letter.sep (strongPowPi G (dL+dR)) |
| `ShannonC7.ComplementLower` | `ShannonC7.c7_compl_lower_num` | def | c7_compl_lower_num : ℕ := 2036699207167477 |
| `ShannonC7.ComplementLower` | `ShannonC7.c7_compl_lower_den` | def | c7_compl_lower_den : ℕ := 1000000000000000 |
| `ShannonC7.ComplementLower` | `ShannonC7.complFrontierCard` | def | complFrontierCard : ℕ := 17773182766527676262000236813691736098131128 |
| `ShannonC7.ComplementLower` | `ShannonC7.c7AdjBool / c7ComplCloseBool / pairwiseBool / allPairsBool` | def | c7AdjBool a b := let d := (a.val+7-b.val)%7; d==1 \|\| d==6; c7ComplCloseBool structural; pairwiseBool/allPairsBool list checkers |
| `ShannonC7.ComplementLower` | `ShannonC7.complSingletonPortCore / complSingletonPartGadget` | def | PortCore/PartGadget constructors from explicit lists lI lO lH lV and anchor points s₀ q₀ with Boolean pairwise checks |
| `ShannonC7.ComplementLower` | `ShannonC7.complNode0 ... complNode7` | def | complNode0 ... complNode7 : PartGadget (strongPow C7ᶜ d_i) with profiles complProf0 ... complProf7 |
| `ShannonC7.ContinuousTorusAndCatalytic` | `ShannonC7.finCyclicDist` | def | finCyclicDist a b := min (a-b).val (b-a).val |
| `ShannonC7.ContinuousTorusAndCatalytic` | `ShannonC7.circ7m` | def | circ7m m : SimpleGraph (Fin (7*m)); Adj u v := u ≠ v ∧ finCyclicDist u v ≤ 2*m - 1 |
| `ShannonC7.ContinuousTorusAndCatalytic` | `ShannonC7.cycle7EmbedCirc7m` | def | cycle7EmbedCirc7m m : cycleGraph 7 ↪g circ7m m via k ↦ k*m |
| `ShannonC7.ContinuousTorusAndCatalytic` | `ShannonC7.c7ProdFinEquivFin / c7ProdTop_adj_imp_circ7m` | def | bijection C7^d vertices with blocks; C7 ⊠ top_m →g circ7m m |
| `ShannonC7.ContinuousTorusAndCatalytic` | `ShannonC7.torus7Dist` | def | torus7Dist a b := min \|a-b\| (7 - \|a-b\|) |
| `ShannonC7.ContinuousTorusAndCatalytic` | `ShannonC7.InTorus7Cube / Torus7Conflict / Torus7Packing` | def | InTorus7Cube x := ∀ i, 0 ≤ x i ∧ x i < 7; Torus7Conflict x y := ∀ i, torus7Dist (x i) (y i) < 2; Torus7Packing S := S ⊆ cube and pairwise non-conflicting |
| `ShannonC7.ContinuousTorusAndCatalytic` | `ShannonC7.LovaszCert.ofSpanningSubgraph` | def | LovaszCert.ofSpanningSubgraph (spanning subgraph embedding) : LovaszCert |
| `ShannonC7.ContinuousTorusAndCatalytic` | `ShannonC7.c7ComplLovaszCert` | def | c7ComplLovaszCert : LovaszCert for C7ᶜ |
| `ShannonC7.LinearPrimeCayley` | `ShannonC7.primeCayleyGraph` | def | primeCayleyGraph p S : SimpleGraph (ZMod p); Adj u v := u ≠ v ∧ (u-v ∈ S ∨ v-u ∈ S) |
| `ShannonC7.LinearPrimeCayley` | `ShannonC7.cayleyNonEdges` | def | cayleyNonEdges p S : Finset (ZMod p) := {a ≠ 0 \| ¬ Adj 0 a} |
| `ShannonC7.LinearPrimeCayley` | `ShannonC7.primeCycleGraph / primeCycleComplGraph` | def | primeCycleGraph p := primeCayleyGraph p {1,-1}; primeCycleComplGraph p := primeCayleyGraph p ((univ.erase 0) \ {1,-1}) |
| `ShannonC7.LinearPrimeCayley` | `ShannonC7.primeCayley7_compl_eq_c7Compl / primeCayley5IsoCycleGraph5` | def | canonical isomorphisms to (cycleGraph 7)ᶜ, cycleGraph 5 and cycleGraph p |
| `ShannonC7.LinearPrimeCayley` | `ShannonC7.IsLinearIndepSet` | def | IsLinearIndepSet G n W : Prop := W is a ZMod p-submodule of (Fin n → ZMod p) whose nonzero vectors are pairwise non-adjacent in strongPowPi G n |
| `ShannonC7.LinearPrimeCayley` | `ShannonC7.linearIndepNum` | def | linearIndepNum G n : ℕ := max cardinality of vector subspaces W satisfying IsLinearIndepSet |
| `ShannonC7.LinearPrimeCayley` | `ShannonC7.linearShannonCapacity` | def | linearShannonCapacity G : ℝ := sSup { \|W\|^(1/n) } |
| `ShannonC7.LinearPrimeCayley` | `ShannonC7.circulantG19_7` | def | circulantG19_7 : SimpleGraph (ZMod 19) := primeCayleyGraph 19 H7 |
| `ShannonC7.Stage20Records` | `ShannonC7.c7_compl_lower_num_s20` | def | c7_compl_lower_num_s20 : ℕ := 2056599295491104 |
| `ShannonC7.Stage20Records` | `ShannonC7.c7_compl_lower_den_s20` | def | c7_compl_lower_den_s20 : ℕ := 1000000000000000 |
| `ShannonC7.Stage20Records` | `ShannonC7.Stage20Records.champShiftVec / champHVec / champVVec` | def | private Vec8N constants (4,6,3,5,5,4,5,0), (1,2,5,4,1,2,5,4), (1,0,0,4,1,0,0,4) |
| `ShannonC7.Stage20Records` | `ShannonC7.Stage20Records.lift320List / champXList / champI0 / champX` | def | lift320List : List Vec8N (length 320); champXList = lift320List.map (shiftVec8 champShiftVec); champXList length 320; champX/champI0 : Finset (Fin 8 → ZMod 7) |
| `ShannonC7.Stage20Records` | `ShannonC7.Stage20Records.champR8` | def | champR8 : Realisation Letter Letter.sep (strongPowPi C7ᶜ 8) with P .B=champI0.erase H, .N=filter outside H,V (308), .A=close to V (6), .D=close to H (6), .O=∅, .H={H}, .V={V} |
| `ShannonC7.Stage20Records` | `ShannonC7.Stage20Records.s2aStep / s3bStep / s2aW / s3bW / k4aW` | def | s2aStep, s3bStep lift a Realisation on C7ᶜ using S2a/S3b; s2aW/s3bW/k4aW compute weight vectors; champR16..champR1536 are iterated lifts; champCard6144 := k4aW (s3bW (s2aW^6 champW0)) |
| `ShannonC7.Stage20Records` | `ShannonC7.Stage20Records.wC5C7c4Set / wC7c4M17List / c7pow3C5List / wC5C7_4List / wC5C7_4Slice` | def | Explicit word-list witnesses: wC5C7c4List : List (ℕ × Vec4N) length 40; wC7c4M17List : List Vec4N length 17; c7pow3C5List : List (Vec3N × ℕ) length 74; wC5C7_4List : List (ℕ × Vec4N) length 236 sliced 49,46,46,46,49; c7pow3C5Set length 19 for C5⊠C7³ |
| `ShannonC7.Stage20Records` | `ShannonC7.Stage20Records.Vec3N / Vec4N / Vec8N / c7cCloseNat / c5CloseNat / pairwiseNoClose` | def | abbrev Vec3N := ℕ×ℕ×ℕ; Vec4N; Vec8N; private computable closeness functions mod 7 / mod 5 and pairwiseNoClose list validator with soundness theorem |
| `ShannonC7.Stage21Records` | `ShannonC7.Stage21Records.paleyGraph` | def | paleyGraph p (hneg1 : ∃ i, i*i = -1) : SimpleGraph (ZMod p); Adj x y := x ≠ y ∧ ∃ t, t*t = y - x |
| `ShannonC7.Stage21Records` | `ShannonC7.Stage21Records.Paley5 / Paley13 / Paley17 / Paley29 / paleyGraphSelfCompl` | abbrev/def | Abbreviations for paleyGraph at p=5,13,17,29; canonical self-complementarity isomorphism |
| `ShannonC7.Stage21Records` | `ShannonC7.Stage21Records.coNormalProd` | def | coNormalProd G H on V×W: adjacency iff both coordinates adjacent or both equal? (co-normal product) |
| `ShannonC7.Stage21Records` | `ShannonC7.Stage21Records.StrictVecColoring` | structure | structure StrictVecColoring (G) (k : ℕ) where vec : V → Fin k → ℝ; ne_zero; adj_neg : ∀ x y, G.Adj x y → ∑ i, vec x i * vec y i < 0 |
| `ShannonC7.Stage21Records` | `ShannonC7.Stage21Records.IsIndepZero3` | structure | structure IsIndepZero3 (G) (T : V→V→V→F) where diag_ne_zero; indep_zero : pairwise non-adjacent distinct triple ⇒ T x y z = 0 |
| `ShannonC7.Stage21Records` | `ShannonC7.Stage21Records.lpDualMap` | def | lpDualMap p x := if x < 0 then -(\|x\|^(p-1)) else \|x\|^(p-1) |
| `ShannonC7.Stage21Records` | `ShannonC7.Stage21Records.baseR5Fibers` | def | baseR5Fibers : ZMod 5 → Finset (Fin 5 → ZMod 7) with fibre 0=B, 1=H, 2=A∪N, 3=D, 4=V |
| `ShannonC7.Stage21Records` | `ShannonC7.Stage21Records.w8F0..w8F4 / w8Fibers` | def | private List Vec3N witnesses of sizes 28,5,10,22,5; w8Fibers : ZMod 5 → Finset (Fin 3 → ZMod 7) |
| `ShannonC7.Stage21Records` | `ShannonC7.Stage21Records.w9F0..w9F4 / list4_sep / list3_sep` | def | private List Vec4N witnesses of sizes 101,7,60,46,7; reusable list3/list4 independence and separation soundness lemmas |
| `ShannonC7.Stage21Records` | `ShannonC7.Stage21Records.rot5 / neg5 / actZ10` | def | rot5, neg5 : cyclic C5 coordinate operations; actZ10 group action on C7^5 |
| `ShannonC7.Stage21C2Records` | `ShannonC7.Stage21C2Records.C5FiberIndep` | structure | structure C5FiberIndep (G) (U : ZMod 5 → Finset V) where indep : ∀ h, G.IsIndepSet (U h); sep : ∀ h₁ h₂, C5.Adj h₁ h₂ → ∀ x∈U h₁ y∈U h₂, ¬(x=y ∨ G.Adj x y) |
| `ShannonC7.Stage21C2Records` | `ShannonC7.Stage21C2Records.signed4C5 / q8GenI / q8GenJ / z8GenB21` | def | signed4C5 : Fin 5 → ZMod 7 → Fin 5 → ZMod 7; q8GenI,q8GenJ,z8GenB21 generate order-8 symmetry actions on coordinates |
| `ShannonC7.Stage21C2Records` | `ShannonC7.Stage21C2Records.commonNbrUnion` | def | commonNbrUnion H u v : Finset V |
| `ShannonC7.Stage21C2Records` | `ShannonC7.Stage21C2Records.IsOrientedFitting` | structure | structure IsOrientedFitting (G) (M : Matrix V V F) : Prop |
| `ShannonC7.Stage21C2Records` | `ShannonC7.Stage21C2Records.cay41H10 / cay41Graph` | def | cay41H10 = {1,4,10,16,18,23,25,31,37,40} : Finset (ZMod 41); cay41Graph on ZMod 41 with Adj u v := u-v ∈ cay41H10 |
| `ShannonC7.Stage21C2Records` | `ShannonC7.Stage21C2Records.g5_19SepP0 / sg5_19SepP1 / g10aSepP1 / s15SepP0 / s15SepP1` | def | SepFamily objects on C7^5, C7^? with 19-index separation relation sep_p0 : Fin 19 → Fin 19 → Bool; g5_19Tries15 : Fin 19 → Trie7 5; checkTrieFamily soundness |
| `ShannonC7.Stage21C2Records` | `ShannonC7.Stage21C2Records.s15C5FibersC7` | def | s15C5FibersC7 (h : ZMod 5) : Finset (Fin 15 → ZMod 7) built from s15FibIndices and s15SepP0.sets |
| `ShannonC7.Stage21C2Records` | `ShannonC7.Stage21C2Records.c2w8F0..c2w8F4 / c2w9F0..c2w9F4` | def | private List Vec3N2 witnesses of sizes 28,5,10,22,5 and private List Vec4N2 witnesses of sizes 95,13,64,37,13; checked by pairwiseNoClose2/crossNoClose2 |
| `ShannonC7.Stage21C2Records` | `ShannonC7.Stage21C2Records.zCircleRat / multilinearCircleEmb` | def | zCircleRat k : ℂ := ((1-k²)/(1+k²), 2k/(1+k²)); multilinearCircleEmb x S := ∏ j∈S, zCircleRat (x j).val |
| `ShannonC7.Main` | `ShannonC7.OpenQuestion_StrictGap` | def | OpenQuestion_StrictGap : Prop |
| `ShannonC7.Main` | `ShannonC7.OpenQuestion_ExactValue` | def | OpenQuestion_ExactValue : Prop |
| `verify/e2e_audit.lean` | `E2EAudit.c7Textbook` | def | c7Textbook : SimpleGraph (Fin 7) |
| `verify/e2e_audit.lean` | `E2EAudit.strongPowTextbook` | def | strongPowTextbook G d : SimpleGraph (Fin d → V) |
| `verify/e2e_audit.lean` | `E2EAudit.strongPowC7Textbook` | def | strongPowC7Textbook d : SimpleGraph (Fin d → Fin 7) |
| `verify/e2e_audit.lean` | `E2EAudit.shannonSetTextbook` | def | shannonSetTextbook : Set ℝ |
| `verify/e2e_audit.lean` | `E2EAudit.shannonCapacityTextbook` | noncomputable def | shannonCapacityTextbook : ℝ |

## 4. Reusable existing theorems (from worker inventories)

| Module | Name | Kind | Statement / summary |
|---|---|---|---|
| `ShannonC7.Defs` | `ShannonC7.strongProd_adj` | theorem | strongProd_adj {V : Type u} {W : Type v} (G : SimpleGraph V) (H : SimpleGraph W) (x y : V × W) : (G ⊠ H).Adj x y ↔ x ≠ y ∧ (x.1 = y.1 ∨ G.Adj x.1 y.1) ∧ (x.2 = y.2 ∨ H.Adj x.2 y.2) |
| `ShannonC7.Defs` | `ShannonC7.eq_or_strongProd_adj` | theorem | eq_or_strongProd_adj {V : Type u} {W : Type v} {G : SimpleGraph V} {H : SimpleGraph W} {x y : V × W} : x = y ∨ (G ⊠ H).Adj x y ↔ (x.1 = y.1 ∨ G.Adj x.1 y.1) ∧ (x.2 = y.2 ∨ H.Adj x.2 y.2) |
| `ShannonC7.Defs` | `ShannonC7.card_strongPowV` | theorem | card_strongPowV {V : Type u} [Fintype V] (d : ℕ) : Fintype.card (StrongPowV V d) = (Fintype.card V) ^ d |
| `ShannonC7.Defs` | `ShannonC7.strongPowPi_adj` | theorem | strongPowPi_adj {V : Type u} (G : SimpleGraph V) (d : ℕ) (x y : Fin d → V) : (strongPowPi G d).Adj x y ↔ x ≠ y ∧ ∀ i : Fin d, x i = y i ∨ G.Adj (x i) (y i) |
| `ShannonC7.Defs` | `ShannonC7.eq_or_strongPowPi_adj` | theorem | eq_or_strongPowPi_adj {V : Type u} {G : SimpleGraph V} {d : ℕ} {x y : Fin d → V} : x = y ∨ (strongPowPi G d).Adj x y ↔ ∀ i : Fin d, x i = y i ∨ G.Adj (x i) (y i) |
| `ShannonC7.Defs` | `ShannonC7.isIndepSet_map_iso` | theorem | isIndepSet_map_iso {V : Type u} {W : Type v} {G : SimpleGraph V} {H : SimpleGraph W} (e : G ≃g H) {s : Finset V} (hs : G.IsIndepSet (s : Set V)) : H.IsIndepSet ((s.map e.toEquiv.toEmbedding : Finset W) : Set W) |
| `ShannonC7.Defs` | `ShannonC7.iso_indepNum_eq` | theorem | iso_indepNum_eq {V : Type u} {W : Type v} {G : SimpleGraph V} {H : SimpleGraph W} (e : G ≃g H) : G.indepNum = H.indepNum |
| `ShannonC7.Defs` | `ShannonC7.strongPow_indepNum_eq_pi` | theorem | strongPow_indepNum_eq_pi {V : Type u} (G : SimpleGraph V) (d : ℕ) : (strongPow G d).indepNum = (strongPowPi G d).indepNum |
| `ShannonC7.Defs` | `ShannonC7.indepNum_le_card` | theorem | indepNum_le_card {V : Type u} [Fintype V] (G : SimpleGraph V) : G.indepNum ≤ Fintype.card V |
| `ShannonC7.Defs` | `ShannonC7.strongPow_indepNum_le_card_pow` | theorem | strongPow_indepNum_le_card_pow {V : Type u} [Fintype V] (G : SimpleGraph V) (d : ℕ) : (strongPow G d).indepNum ≤ (Fintype.card V) ^ d |
| `ShannonC7.Defs` | `ShannonC7.indepNum_mul_le` | theorem | indepNum_mul_le {V : Type u} {W : Type v} [Fintype V] [Fintype W] (G : SimpleGraph V) (H : SimpleGraph W) : G.indepNum * H.indepNum ≤ (G ⊠ H).indepNum |
| `ShannonC7.Defs` | `ShannonC7.shannonSet_eq_pi` | theorem | shannonSet_eq_pi {V : Type*} [Fintype V] (G : SimpleGraph V) : shannonSet G = {x : ℝ \| ∃ d : ℕ, 0 < d ∧ x = ((strongPowPi G d).indepNum : ℝ) ^ (1 / (d : ℝ))} |
| `ShannonC7.Defs` | `ShannonC7.shannonSet_nonempty` | theorem | shannonSet_nonempty {V : Type*} [Fintype V] (G : SimpleGraph V) : (shannonSet G).Nonempty |
| `ShannonC7.Defs` | `ShannonC7.shannonSet_bddAbove` | theorem | shannonSet_bddAbove {V : Type*} [Fintype V] (G : SimpleGraph V) : BddAbove (shannonSet G) |
| `ShannonC7.Defs` | `ShannonC7.shannonCapacity_nonneg` | theorem | shannonCapacity_nonneg {V : Type*} [Fintype V] (G : SimpleGraph V) : 0 ≤ shannonCapacity G |
| `ShannonC7.Defs` | `ShannonC7.shannonCapacity_congr` | theorem | shannonCapacity_congr {V W : Type*} [Fintype V] [Fintype W] {G : SimpleGraph V} {H : SimpleGraph W} (e : G ≃g H) : shannonCapacity G = shannonCapacity H |
| `ShannonC7.Defs` | `ShannonC7.le_shannonCapacity_of_indepSet` | theorem | le_shannonCapacity_of_indepSet {V : Type*} [Fintype V] (G : SimpleGraph V) {d : ℕ} (hd : 0 < d) {s : Finset (StrongPowV V d)} (hs : (strongPow G d).IsIndepSet (s : Set (StrongPowV V d))) : (s.card : ℝ) ^ (1 / (d : ℝ)) ≤ shannonCapacity G |
| `ShannonC7.Defs` | `ShannonC7.le_shannonCapacity_of_indepSet_pi` | theorem | le_shannonCapacity_of_indepSet_pi {V : Type*} [Fintype V] (G : SimpleGraph V) {d : ℕ} (hd : 0 < d) {s : Finset (Fin d → V)} (hs : (strongPowPi G d).IsIndepSet (s : Set (Fin d → V))) : (s.card : ℝ) ^ (1 / (d : ℝ)) ≤ shannonCapacity G |
| `ShannonC7.Defs` | `ShannonC7.shannonCapacity_le` | theorem | shannonCapacity_le {V : Type*} [Fintype V] (G : SimpleGraph V) {B : ℝ} (hB : 0 ≤ B) (h : ∀ d : ℕ, 0 < d → ((strongPow G d).indepNum : ℝ) ≤ B ^ d) : shannonCapacity G ≤ B |
| `ShannonC7.Fekete` | `ShannonC7.strongPow_indepNum_mul_le` | theorem | strongPow_indepNum_mul_le {V : Type*} [Fintype V] (G : SimpleGraph V) (m n : ℕ) : (strongPow G m).indepNum * (strongPow G n).indepNum ≤ (strongPow G (m + n)).indepNum |
| `ShannonC7.Fekete` | `ShannonC7.strongPowPi_indepNum_mul_le` | theorem | strongPowPi_indepNum_mul_le {V : Type*} [Fintype V] (G : SimpleGraph V) (m n : ℕ) : (strongPowPi G m).indepNum * (strongPowPi G n).indepNum ≤ (strongPowPi G (m + n)).indepNum |
| `ShannonC7.Fekete` | `ShannonC7.strongPowPi_indepNum_pos` | theorem | strongPowPi_indepNum_pos {V : Type*} [Fintype V] [Nonempty V] (G : SimpleGraph V) (d : ℕ) : 0 < (strongPowPi G d).indepNum |
| `ShannonC7.Fekete` | `ShannonC7.shannonCapacity_tendsto` | theorem | shannonCapacity_tendsto {V : Type*} [Fintype V] [Nonempty V] (G : SimpleGraph V) : Filter.Tendsto (fun d : ℕ => ((strongPowPi G d).indepNum : ℝ) ^ (1 / (d : ℝ))) Filter.atTop (nhds (shannonCapacity G)) |
| `ShannonC7.CycleC7` | `ShannonC7.c7_adj` | theorem | c7_adj (u v : ZMod 7) : C7.Adj u v ↔ u - v = 1 ∨ v - u = 1 |
| `ShannonC7.CycleC7` | `ShannonC7.c7_adj_add_one` | theorem | c7_adj_add_one (i : ZMod 7) : C7.Adj i (i + 1) |
| `ShannonC7.CycleC7` | `ShannonC7.shannonCapacity_c7_eq_cycleGraph` | theorem | shannonCapacity_c7_eq_cycleGraph : shannonCapacity C7 = shannonCapacity (SimpleGraph.cycleGraph 7) |
| `ShannonC7.CycleC7` | `ShannonC7.c7_sliceDoubleCount` | theorem | c7_sliceDoubleCount {W : Type*} [Fintype W] (H : SimpleGraph W) : 2 * (C7 ⊠ H).indepNum ≤ 7 * H.indepNum |
| `ShannonC7.Decimal` | `ShannonC7.le_rpow_of_nat_pow` | theorem | le_rpow_of_nat_pow {d N num den : ℕ} (hd : 0 < d) (hden : 0 < den) (hpow : num ^ d ≤ den ^ d * N) : (num : ℝ) / (den : ℝ) ≤ (N : ℝ) ^ (1 / (d : ℝ)) |
| `ShannonC7.Decimal` | `ShannonC7.le_shannonCapacity_of_nat_pow` | theorem | le_shannonCapacity_of_nat_pow {V : Type*} [Fintype V] {G : SimpleGraph V} {d N num den : ℕ} (hd : 0 < d) (hden : 0 < den) (hN : N ≤ (strongPow G d).indepNum) (hpow : num ^ d ≤ den ^ d * N) : (num : ℝ) / (den : ℝ) ≤ shannonCapacity G |
| `ShannonC7.Decimal` | `ShannonC7.le_shannonCapacity_of_nat_pow_pi` | theorem | le_shannonCapacity_of_nat_pow_pi {V : Type*} [Fintype V] {G : SimpleGraph V} {d N num den : ℕ} (hd : 0 < d) (hden : 0 < den) (hN : N ≤ (strongPowPi G d).indepNum) (hpow : num ^ d ≤ den ^ d * N) : (num : ℝ) / (den : ℝ) ≤ shannonCapacity G |
| `ShannonC7.Decimal` | `ShannonC7.le_shannonCapacity_cycleGraph7_of_nat_pow` | theorem | le_shannonCapacity_cycleGraph7_of_nat_pow {d N num den : ℕ} (hd : 0 < d) (hden : 0 < den) (hN : N ≤ (strongPow C7 d).indepNum) (hpow : num ^ d ≤ den ^ d * N) : (num : ℝ) / (den : ℝ) ≤ shannonCapacity (SimpleGraph.cycleGraph 7) |
| `ShannonC7.Decimal` | `ShannonC7.nat_pow_le_of_ble` | theorem | nat_pow_le_of_ble {num den d N : ℕ} (h : Nat.ble (num ^ d) (den ^ d * N) = true) : num ^ d ≤ den ^ d * N |
| `ShannonC7.Lovasz` | `ShannonC7.posSemidef_allOnes` | theorem | (V : Type*) → [Fintype V] → (Matrix.of fun _ _ : V => (1 : ℝ)).PosSemidef |
| `ShannonC7.Lovasz` | `ShannonC7.posSemidef_gram_inner` | theorem | {V E : Type*} → [Fintype V] → [NormedAddCommGroup E] → [InnerProductSpace ℝ E] → (w : V → E) → (Matrix.of fun i j => inner ℝ (w i) (w j)).PosSemidef |
| `ShannonC7.Lovasz` | `ShannonC7.posSemidef_cos_sub` | theorem | {V : Type*} → [Fintype V] → (θ : V → ℝ) → (Matrix.of fun i j => Real.cos (θ i - θ j)).PosSemidef |
| `ShannonC7.Lovasz` | `ShannonC7.LovaszCert.diag_nonneg` | theorem | (cert : LovaszCert G β) (i : V) : 0 ≤ cert.W i i |
| `ShannonC7.Lovasz` | `ShannonC7.LovaszCert.W_psd` | theorem | (cert : LovaszCert G β) : cert.W.PosSemidef |
| `ShannonC7.Lovasz` | `ShannonC7.LovaszCert.card_le` | theorem | (cert : LovaszCert G β) {s : Finset V} (hs : G.IsIndepSet (s : Set V)) : (s.card : ℝ) ≤ β⁻¹ |
| `ShannonC7.Lovasz` | `ShannonC7.LovaszCert.indepNum_le` | theorem | (cert : LovaszCert G β) : (G.indepNum : ℝ) ≤ β⁻¹ |
| `ShannonC7.Lovasz` | `ShannonC7.shannonCapacity_le_of_cert` | theorem | (cert : LovaszCert G β) : shannonCapacity G ≤ β⁻¹ |
| `ShannonC7.Lovasz` | `ShannonC7.shannonCapacity_le_of_orthonormalRep` | theorem | (hβ : 0 < β) → (u : V → E) → (c : E) → ‖c‖ = 1 → (∀ v, ‖u v‖ = 1) → (∀ i j, i ≠ j → ¬ G.Adj i j → inner ℝ (u i) (u j) = 0) → (∀ v, β ≤ (inner ℝ c (u v)) ^ 2) → shannonCapacity G ≤ β⁻¹ |
| `ShannonC7.Lovasz` | `ShannonC7.c5_shannonCapacity_eq_sqrt_five` | theorem | shannonCapacity (SimpleGraph.cycleGraph 5) = Real.sqrt 5 |
| `ShannonC7.LovaszC7` | `ShannonC7.oddCycle_upper_lovasz` | theorem | (k : ℕ) (hk : 1 ≤ k) : shannonCapacity (SimpleGraph.cycleGraph (2 * k + 1)) ≤ ((2 * k + 1 : ℝ) * Real.cos (Real.pi / (2 * k + 1))) / (1 + Real.cos (Real.pi / (2 * k + 1))) |
| `ShannonC7.LovaszC7` | `ShannonC7.c7_upper_lovasz` | theorem | shannonCapacity (SimpleGraph.cycleGraph 7) ≤ lovaszThetaC7 |
| `ShannonC7.LovaszC7` | `ShannonC7.oddCycle_compl_upper_lovasz` | theorem | (k : ℕ) (hk : 1 ≤ k) : shannonCapacity (SimpleGraph.cycleGraph (2 * k + 1))ᶜ ≤ 1 + (Real.cos (Real.pi / (2 * k + 1 : ℝ)))⁻¹ |
| `ShannonC7.LovaszC7` | `ShannonC7.c7_compl_upper_lovasz` | theorem | shannonCapacity (SimpleGraph.cycleGraph 7)ᶜ ≤ 1 + (Real.cos (Real.pi / 7))⁻¹ |
| `ShannonC7.CubicBounds` | `ShannonC7.cos_pi_div_seven_cubic` | theorem | 8 * (Real.cos (Real.pi / 7)) ^ 3 - 4 * (Real.cos (Real.pi / 7)) ^ 2 - 4 * Real.cos (Real.pi / 7) + 1 = 0 |
| `ShannonC7.CubicBounds` | `ShannonC7.lovaszThetaC7_cubic` | theorem | lovaszThetaC7 ^ 3 + 7 * lovaszThetaC7 ^ 2 - 49 * lovaszThetaC7 + 49 = 0 |
| `ShannonC7.CubicBounds` | `ShannonC7.lovaszThetaC7_gt_three` | theorem | 3 < lovaszThetaC7 |
| `ShannonC7.CubicBounds` | `ShannonC7.lovaszThetaC7_lt_of_cubic_pos` | theorem | {q : ℝ} (hq : 3 ≤ q) (hp : 0 < q ^ 3 + 7 * q ^ 2 - 49 * q + 49) : lovaszThetaC7 < q |
| `ShannonC7.CubicBounds` | `ShannonC7.lovaszThetaC7_lt_rational` | theorem | lovaszThetaC7 < (3317667207395 : ℝ) / 1000000000000 |
| `ShannonC7.CubicBounds` | `ShannonC7.c7_upper_rational` | theorem | shannonCapacity (SimpleGraph.cycleGraph 7) < (3317667207395 : ℝ) / 1000000000000 |
| `ShannonC7.CubicBounds` | `ShannonC7.lovaszThetaC7_pow_ne_rat` | theorem | (d : ℕ) (hd : 0 < d) (r : ℚ) : lovaszThetaC7 ^ d ≠ (r : ℝ) |
| `ShannonC7.CubicBounds` | `ShannonC7.c7_lovasz_unattainable` | theorem | (d : ℕ) (hd : 0 < d) : ((strongPowPi (SimpleGraph.cycleGraph 7) d).indepNum : ℝ) ^ (1 / (d : ℝ)) < lovaszThetaC7 |
| `ShannonC7.Haemers` | `ShannonC7.card_le_rank_of_fitting` | theorem | {V : Type u} [Fintype V] {F : Type v} [Field F] {G : SimpleGraph V} {M : Matrix V V F} (hM : IsFittingMatrix G M) {s : Finset V} (hs : G.IsIndepSet (s : Set V)) : s.card ≤ M.rank |
| `ShannonC7.Haemers` | `ShannonC7.indepNum_le_rank_of_fitting` | theorem | {V : Type u} [Fintype V] {F : Type v} [Field F] {G : SimpleGraph V} {M : Matrix V V F} (hM : IsFittingMatrix G M) : G.indepNum ≤ M.rank |
| `ShannonC7.Haemers` | `ShannonC7.exists_mul_eq_of_rank` | theorem | {m n F : Type*} [Fintype n] [Field F] (A : Matrix m n F) : ∃ (L : Matrix m (Fin A.rank) F) (R : Matrix (Fin A.rank) n F), L * R = A |
| `ShannonC7.Haemers` | `ShannonC7.rank_kronecker_le` | theorem | {l m n p F : Type*} [Fintype m] [Fintype p] [Field F] (M : Matrix l m F) (N : Matrix n p F) : (M ⊗ₖ N).rank ≤ M.rank * N.rank |
| `ShannonC7.Haemers` | `ShannonC7.IsFittingMatrix.kronecker` | theorem | {V W F : Type*} [MulZeroClass F] [NoZeroDivisors F] {G : SimpleGraph V} {H : SimpleGraph W} {M : Matrix V V F} {N : Matrix W W F} (hM : IsFittingMatrix G M) (hN : IsFittingMatrix H N) : IsFittingMatrix (G ⊠ H) (M ⊗ₖ N) |
| `ShannonC7.Haemers` | `ShannonC7.kroneckerPow_isFittingMatrix` | theorem | {V : Type u} {F : Type v} [Field F] {G : SimpleGraph V} {M : Matrix V V F} (hM : IsFittingMatrix G M) : ∀ d : ℕ, IsFittingMatrix (strongPow G d) (kroneckerPow M d) |
| `ShannonC7.Haemers` | `ShannonC7.rank_kroneckerPow_le` | theorem | {V : Type u} [Fintype V] {F : Type v} [Field F] (M : Matrix V V F) : ∀ d : ℕ, (kroneckerPow M d).rank ≤ M.rank ^ d |
| `ShannonC7.Haemers` | `ShannonC7.shannonCapacity_le_haemers_rank` | theorem | {V : Type u} [Fintype V] {F : Type v} [Field F] {G : SimpleGraph V} {M : Matrix V V F} (hM : IsFittingMatrix G M) : shannonCapacity G ≤ (M.rank : ℝ) |
| `ShannonC7.Haemers` | `ShannonC7.haemers_minrank_c7_ge_four` | theorem | {F : Type v} [Field F] (M : Matrix (Fin 7) (Fin 7) F) (hM : IsFittingMatrix (SimpleGraph.cycleGraph 7) M) : 4 ≤ M.rank |
| `ShannonC7.NonPerronBarrier` | `ShannonC7.lovaszCubicPoly_natDegree` | theorem | lovaszCubicPoly.natDegree = 3 |
| `ShannonC7.NonPerronBarrier` | `ShannonC7.lovaszCubicPoly_not_isRoot` | theorem | (r : ℚ) : ¬ lovaszCubicPoly.IsRoot r |
| `ShannonC7.NonPerronBarrier` | `ShannonC7.lovaszCubicPoly_irreducible` | theorem | Irreducible lovaszCubicPoly |
| `ShannonC7.NonPerronBarrier` | `ShannonC7.eval₂_lovaszCubicPoly` | theorem | (x : ℝ) : lovaszCubicPoly.eval₂ (Rat.castHom ℝ) x = x ^ 3 + 7 * x ^ 2 - 49 * x + 49 |
| `ShannonC7.NonPerronBarrier` | `ShannonC7.lovaszThetaC7_isRoot_lovaszCubicPoly` | theorem | lovaszCubicPoly.eval₂ (Rat.castHom ℝ) lovaszThetaC7 = 0 |
| `ShannonC7.NonPerronBarrier` | `ShannonC7.exists_lovaszCubic_root_lt_neg_eleven` | theorem | ∃ β : ℝ, β ^ 3 + 7 * β ^ 2 - 49 * β + 49 = 0 ∧ β < -11 |
| `ShannonC7.NonPerronBarrier` | `ShannonC7.lovaszCubic_eval₂_int_conj` | theorem | (p : ℤ[X]) (d : ℕ) (_hd : 0 < d) (hp : p.eval₂ (Int.castRingHom ℝ) (lovaszThetaC7 ^ d) = 0) {β : ℝ} (hβ : β ^ 3 + 7 * β ^ 2 - 49 * β + 49 = 0) : p.eval₂ (Int.castRingHom ℝ) (β ^ d) = 0 |
| `ShannonC7.NonPerronBarrier` | `ShannonC7.exists_larger_abs_root_of_int_poly` | theorem | (p : ℤ[X]) (d : ℕ) (hd : 0 < d) (hp : p.eval₂ (Int.castRingHom ℝ) (lovaszThetaC7 ^ d) = 0) : ∃ μ : ℝ, μ ≠ lovaszThetaC7 ^ d ∧ p.eval₂ (Int.castRingHom ℝ) μ = 0 ∧ lovaszThetaC7 ^ d < \|μ\| |
| `ShannonC7.NonPerronBarrier` | `ShannonC7.lovaszThetaC7_pow_not_perron` | theorem | (d : ℕ) (hd : 0 < d) : ¬ IsPerronNumber (lovaszThetaC7 ^ d) |
| `ShannonC7.NonPerronBarrier` | `ShannonC7.lovaszThetaC7_not_perron` | theorem | ¬ IsPerronNumber lovaszThetaC7 |
| `ShannonC7.NonPerronBarrier` | `ShannonC7.no_int_matrix_dominant_eigenvalue_lovaszThetaC7_pow` | theorem | {n : ℕ} (M : Matrix (Fin n) (Fin n) ℤ) (d : ℕ) (hd : 0 < d) (hroot : M.charpoly.eval₂ (Int.castRingHom ℝ) (lovaszThetaC7 ^ d) = 0) : ∃ μ : ℝ, μ ≠ lovaszThetaC7 ^ d ∧ M.charpoly.eval₂ (Int.castRingHom ℝ) μ = 0 ∧ lovaszThetaC7 ^ d < \|μ\| |
| `ShannonC7.StructuralBounds` | `ShannonC7.cycleGraph_sliceDoubleCount` | theorem | 2 * (cycleGraph n ⊠ H).indepNum ≤ n * H.indepNum |
| `ShannonC7.StructuralBounds` | `ShannonC7.oddCycle_indepNum` | theorem | (SimpleGraph.cycleGraph (2*k+1)).indepNum = k |
| `ShannonC7.StructuralBounds` | `ShannonC7.oddCycle_pow2_indepNum_le` | theorem | (strongPowPi (cycleGraph (2*k+1)) 2).indepNum ≤ k^2 + k/2 |
| `ShannonC7.StructuralBounds` | `ShannonC7.oddCycle_pow2_indepNum_ge` | theorem | k^2 + k/2 ≤ (strongPowPi (cycleGraph (2*k+1)) 2).indepNum |
| `ShannonC7.StructuralBounds` | `ShannonC7.oddCycle_pow2_indepNum` | theorem | (strongPowPi (cycleGraph (2*k+1)) 2).indepNum = k^2 + k/2 |
| `ShannonC7.StructuralBounds` | `ShannonC7.oddCycle_pow2_indepNum_eq_div` | theorem | (strongPowPi (cycleGraph (2*k+1)) 2).indepNum = (k * (2*k+1)) / 2 |
| `ShannonC7.StructuralBounds` | `ShannonC7.FracCliqueCover.total_nonneg` | theorem | 0 ≤ c.total |
| `ShannonC7.StructuralBounds` | `ShannonC7.FracCliqueCover.ofFamily_total` | theorem | (FracCliqueCover.ofFamily G C w ...).total = ∑ i : ι, w i |
| `ShannonC7.StructuralBounds` | `ShannonC7.FracCliqueCover.unit_total` | theorem | (FracCliqueCover.unit).total = 1 |
| `ShannonC7.StructuralBounds` | `ShannonC7.FracCliqueCover.prod_total` | theorem | (c₁.prod c₂).total = c₁.total * c₂.total |
| `ShannonC7.StructuralBounds` | `ShannonC7.FracCliqueCover.pow_total` | theorem | (c.pow d).total = c.total ^ d |
| `ShannonC7.StructuralBounds` | `ShannonC7.fracIndepSet_le_fracCliqueCover` | theorem | y.total ≤ c.total |
| `ShannonC7.StructuralBounds` | `ShannonC7.fracIndepNum_le_fracCliqueCoverNum` | theorem | fracIndepNum G ≤ fracCliqueCoverNum G |
| `ShannonC7.StructuralBounds` | `ShannonC7.fracCliqueCoverNum_nonneg` | theorem | 0 ≤ fracCliqueCoverNum G |
| `ShannonC7.StructuralBounds` | `ShannonC7.fracCliqueCoverNum_le_of_cover` | theorem | fracCliqueCoverNum G ≤ c.total |
| `ShannonC7.StructuralBounds` | `ShannonC7.indepNum_le_fracCliqueCoverNum` | theorem | (G.indepNum : ℝ) ≤ fracCliqueCoverNum G |
| `ShannonC7.StructuralBounds` | `ShannonC7.shannonCapacity_le_fracCliqueCoverNum` | theorem | shannonCapacity G ≤ fracCliqueCoverNum G |
| `ShannonC7.StructuralBounds` | `ShannonC7.fracCliqueCover_prod_bound` | theorem | ((G ⊠ H).indepNum : ℝ) ≤ fracCliqueCoverNum G * (H.indepNum : ℝ) |
| `ShannonC7.StructuralBounds` | `ShannonC7.fracCliqueCoverNum_mul_le` | theorem | fracCliqueCoverNum (G ⊠ H) ≤ fracCliqueCoverNum G * fracCliqueCoverNum H |
| `ShannonC7.StructuralBounds` | `ShannonC7.cycleGraph_isVertexTransitive` | theorem | IsVertexTransitive (SimpleGraph.cycleGraph n) |
| `ShannonC7.StructuralBounds` | `ShannonC7.isVertexTransitive_compl` | theorem | IsVertexTransitive G → IsVertexTransitive Gᶜ |
| `ShannonC7.StructuralBounds` | `ShannonC7.isVertexTransitive_strongPowPi` | theorem | IsVertexTransitive G → IsVertexTransitive (strongPowPi G d) |
| `ShannonC7.StructuralBounds` | `ShannonC7.fracCliqueCoverNum_eq_card_div_cliqueNum_of_vertexTransitive` | theorem | IsVertexTransitive G → fracCliqueCoverNum G = (Fintype.card V : ℝ) / (G.cliqueNum : ℝ) |
| `ShannonC7.StructuralBounds` | `ShannonC7.shannonCapacity_mul_cliqueNum_le_card_of_vertexTransitive` | theorem | IsVertexTransitive G → shannonCapacity G * (G.cliqueNum : ℝ) ≤ (Fintype.card V : ℝ) |
| `ShannonC7.StructuralBounds` | `ShannonC7.oddCycle_cliqueNum` | theorem | (SimpleGraph.cycleGraph (2*k+1)).cliqueNum = 2  (k ≥ 2) |
| `ShannonC7.StructuralBounds` | `ShannonC7.oddCycle_fracCliqueCoverNum` | theorem | fracCliqueCoverNum (SimpleGraph.cycleGraph (2*k+1)) = (2*k+1 : ℝ) / 2  (k ≥ 2) |
| `ShannonC7.StructuralBounds` | `ShannonC7.c7_fracCliqueCoverNum` | theorem | fracCliqueCoverNum (SimpleGraph.cycleGraph 7) = 7 / 2 |
| `ShannonC7.StructuralBounds` | `ShannonC7.c7_upper_fracCliqueCover` | theorem | shannonCapacity (SimpleGraph.cycleGraph 7) ≤ 7 / 2 |
| `ShannonC7.StructuralBounds` | `ShannonC7.c7_compl_fracCliqueCoverNum` | theorem | fracCliqueCoverNum (SimpleGraph.cycleGraph 7)ᶜ = 7 / 3 |
| `ShannonC7.StructuralBounds` | `ShannonC7.c7_compl_upper_fracCliqueCover` | theorem | shannonCapacity (SimpleGraph.cycleGraph 7)ᶜ ≤ 7 / 3 |
| `ShannonC7.StructuralBounds` | `ShannonC7.lovaszThetaOddCycle_mul_compl` | theorem | lovaszThetaOddCycle k * lovaszThetaOddCycleCompl k = (2*k+1 : ℝ) |
| `ShannonC7.StructuralBounds` | `ShannonC7.lovaszThetaC7_mul_compl` | theorem | lovaszThetaC7 * lovaszThetaC7Compl = 7 |
| `ShannonC7.StructuralBounds` | `ShannonC7.oddCycle_shannonCapacity_mul_compl_le` | theorem | shannonCapacity (cycleGraph (2*k+1)) * shannonCapacity (cycleGraph (2*k+1))ᶜ ≤ (2*k+1 : ℝ) |
| `ShannonC7.StructuralBounds` | `ShannonC7.c7_shannonCapacity_mul_compl_le` | theorem | shannonCapacity (SimpleGraph.cycleGraph 7) * shannonCapacity (SimpleGraph.cycleGraph 7)ᶜ ≤ 7 |
| `ShannonC7.StructuralBounds` | `ShannonC7.cos_pi_div_seven_inv_eq_poly` | theorem | (Real.cos (Real.pi / 7))⁻¹ = -8 * cos^2 + 4 * cos + 4 |
| `ShannonC7.StructuralBounds` | `ShannonC7.lovaszThetaC7_eq_poly_cos` | theorem | lovaszThetaC7 = -8 * (Real.cos (Real.pi / 7))^2 + 12 * Real.cos (Real.pi / 7) - 1 |
| `ShannonC7.StructuralBounds` | `ShannonC7.lovaszThetaC7Compl_eq_poly_cos` | theorem | lovaszThetaC7Compl = -8 * (Real.cos (Real.pi / 7))^2 + 4 * Real.cos (Real.pi / 7) + 5 |
| `ShannonC7.StructuralBounds` | `ShannonC7.lovaszThetaC7Compl_cubic` | theorem | lovaszThetaC7Compl^3 - 7 * lovaszThetaC7Compl^2 + 7 * lovaszThetaC7Compl + 7 = 0 |
| `ShannonC7.StructuralBounds` | `ShannonC7.cos_pi_div_seven_eq_div_lovaszThetaC7` | theorem | Real.cos (Real.pi / 7) = lovaszThetaC7 / (7 - lovaszThetaC7) |
| `ShannonC7.StructuralBounds` | `ShannonC7.cos_pi_div_seven_eq_inv_lovaszThetaC7Compl` | theorem | Real.cos (Real.pi / 7) = (lovaszThetaC7Compl - 1)⁻¹ |
| `ShannonC7.StructuralBounds` | `ShannonC7.card_torusBox` | theorem | (torusBox n d u).card = 2^d  (2 ≤ n) |
| `ShannonC7.StructuralBounds` | `ShannonC7.c7Pow_isIndepSet_iff_pairwiseDisjoint_boxes` | theorem | (strongPowPi C7 d).IsIndepSet S ↔ PairwiseDisjoint (torusBox 7 d) on S |
| `ShannonC7.StructuralBounds` | `ShannonC7.c7Pow_volume_bound` | theorem | 2^d * (strongPowPi (cycleGraph 7) d).indepNum ≤ 7^d |
| `ShannonC7.StructuralBounds` | `ShannonC7.c7Pow_isIndepSet_iff_linf_ge_two` | theorem | (strongPowPi C7 d).IsIndepSet S ↔ ∀ u v ∈ S, u ≠ v → ∃ i, 2 ≤ cyclicDist 7 (u i) (v i) |
| `ShannonC7.StructuralBounds` | `ShannonC7.shannonCapacity_mono_cohom` | theorem | Gᶜ →g Hᶜ → shannonCapacity G ≤ shannonCapacity H |
| `ShannonC7.StructuralBounds` | `ShannonC7.shannonCapacity_mul_le` | theorem | shannonCapacity G * shannonCapacity H ≤ shannonCapacity (G ⊠ H) |
| `ShannonC7.StructuralBounds` | `ShannonC7.card_le_prod_compl_indepNum` | theorem | Fintype.card V ≤ (G ⊠ Gᶜ).indepNum |
| `ShannonC7.StructuralBounds` | `ShannonC7.c7_prod_compl_shannonCapacity_ge_seven` | theorem | (7 : ℝ) ≤ shannonCapacity (cycleGraph 7 ⊠ (cycleGraph 7)ᶜ) |
| `ShannonC7.StructuralBounds` | `ShannonC7.shannonCapacity_cliqueBlowup` | theorem | shannonCapacity (G ⊠ (⊤ : SimpleGraph W)) = shannonCapacity G  [Nonempty W] |
| `ShannonC7.StructuralBounds` | `ShannonC7.shannonCapacity_disjointBlowup` | theorem | shannonCapacity (G ⊠ (⊥ : SimpleGraph (Fin m))) = (m : ℝ) * shannonCapacity G |
| `ShannonC7.StructuralBounds` | `ShannonC7.lexIndepBlowup_indepNum` | theorem | (lexIndepBlowup G k).indepNum = k * G.indepNum |
| `ShannonC7.StructuralBounds` | `ShannonC7.fracCliqueCoverNum_le_of_lexBlowup_cliqueCover` | theorem | 0 < k → HasCliqueCover (lexIndepBlowup G k) m → fracCliqueCoverNum G ≤ m / k |
| `ShannonC7.StructuralBounds` | `ShannonC7.exists_lexBlowup_cliqueCover_of_fracCliqueCover` | theorem | Nonempty V → 0 < ε → ∃ k m, 0 < k ∧ HasCliqueCover (lexIndepBlowup G k) m ∧ m/k ≤ fracCliqueCoverNum G + ε |
| `ShannonC7.StructuralBounds` | `ShannonC7.schrijverTheta_le_lovaszTheta` | theorem | schrijverTheta G ≤ lovaszTheta G |
| `ShannonC7.StructuralBounds` | `ShannonC7.lovaszTheta_le_of_cert` | theorem | LovaszCert G β → lovaszTheta G ≤ β⁻¹ |
| `ShannonC7.StructuralBounds` | `ShannonC7.schrijverTheta_le_of_cert` | theorem | SchrijverCert G β → schrijverTheta G ≤ β⁻¹ |
| `ShannonC7.StructuralBounds` | `ShannonC7.le_lovaszTheta_of_primal` | theorem | X.PosSemidef → X.trace = 1 → (∀ i j, G.Adj i j → X i j = 0) → ∑ i, ∑ j, X i j ≤ lovaszTheta G |
| `ShannonC7.StructuralBounds` | `ShannonC7.le_schrijverTheta_of_primal` | theorem | X.PosSemidef → X.trace = 1 → edge-zero → 0 ≤ X → ∑ i, ∑ j, X i j ≤ schrijverTheta G |
| `ShannonC7.StructuralBounds` | `ShannonC7.indepNum_le_schrijverTheta` | theorem | (G.indepNum : ℝ) ≤ schrijverTheta G |
| `ShannonC7.StructuralBounds` | `ShannonC7.indepNum_le_lovaszTheta` | theorem | (G.indepNum : ℝ) ≤ lovaszTheta G |
| `ShannonC7.StructuralBounds` | `ShannonC7.gilbert32_sq_indep_twenty` | theorem | 20 ≤ (strongPowPi gilbert32 2).indepNum |
| `ShannonC7.StructuralBounds` | `ShannonC7.gilbert32_schrijverTheta_eq_four` | theorem | schrijverTheta gilbert32 = 4 |
| `ShannonC7.StructuralBounds` | `ShannonC7.gilbert32_indep_four` | theorem | gilbert32.indepNum = 4 |
| `ShannonC7.StructuralBounds` | `ShannonC7.gilbert32_schrijver_fails_submult` | theorem | schrijverTheta gilbert32 ^ 2 < ((strongPowPi gilbert32 2).indepNum : ℝ) ∧ schrijverTheta gilbert32 < Real.sqrt 20 ∧ Real.sqrt 20 ≤ shannonCapacity gilbert32 |
| `ShannonC7.StructuralBounds` | `ShannonC7.gilbert32_lovaszTheta_eq` | theorem | lovaszTheta gilbert32 = 16 / 3 |
| `ShannonC7.StructuralBounds` | `ShannonC7.haemers27_minrank_le_seven` | theorem | IsFittingMatrix haemers27 (haemers27FittingMatrix F) ∧ (haemers27FittingMatrix F).rank ≤ 7 ∧ shannonCapacity haemers27 ≤ 7  [Field F] |
| `ShannonC7.StructuralBounds` | `ShannonC7.haemers27_canonical_fitting_rank_eq_seven` | theorem | (haemers27FittingMatrix F).rank = 7  [Field F] [CharZero F] |
| `ShannonC7.StructuralBounds` | `ShannonC7.haemers27_lovaszTheta_eq_nine` | theorem | lovaszTheta haemers27 = 9 |
| `ShannonC7.StructuralBounds` | `ShannonC7.haemers27_haemers_beats_lovasz` | theorem | 6 ≤ (haemers27.indepNum : ℝ) ∧ (haemers27.indepNum : ℝ) ≤ shannonCapacity haemers27 ∧ shannonCapacity haemers27 ≤ 7 ∧ 7 < lovaszTheta haemers27 |
| `ShannonC7.StructuralBounds` | `ShannonC7.schlafli27_exact` | theorem | schlafli27.indepNum = 3 ∧ shannonCapacity schlafli27 = 3 ∧ lovaszTheta schlafli27 = 3 |
| `ShannonC7.StructuralBounds` | `ShannonC7.haemers27_schlafli27_gate_g3` | theorem | shannonCapacity haemers27 * shannonCapacity schlafli27 ≤ 21 ∧ (21 : ℝ) < lovaszTheta haemers27 * lovaszTheta schlafli27 |
| `ShannonC7.StructuralBounds` | `ShannonC7.indepNum_mul_le_of_fracHaemersRep` | theorem | FracHaemersRep G F s d → G.indepNum * s ≤ d |
| `ShannonC7.StructuralBounds` | `ShannonC7.shannonCapacity_le_fracHaemers` | theorem | shannonCapacity G ≤ fracHaemers F G |
| `ShannonC7.StructuralBounds` | `ShannonC7.fracHaemers_le_rank_of_fitting` | theorem | IsFittingMatrix G M → fracHaemers F G ≤ (M.rank : ℝ) |
| `ShannonC7.StructuralBounds` | `ShannonC7.fracHaemers_oddCycle` | theorem | fracHaemers F (SimpleGraph.cycleGraph (2*k+1)) = (2*k+1 : ℝ) / 2  [Field F] (k ≥ 2) |
| `ShannonC7.StructuralBounds` | `ShannonC7.fracHaemers_c7` | theorem | fracHaemers F (SimpleGraph.cycleGraph 7) = 7 / 2  [Field F] |
| `ShannonC7.StructuralBounds` | `ShannonC7.lovaszThetaC7_lt_fracHaemers_c7` | theorem | lovaszThetaC7 < fracHaemers F (SimpleGraph.cycleGraph 7)  [Field F] |
| `ShannonC7.ComplementDuality` | `ShannonC7.indepNum_c7_prod_compl_ge_seven` | theorem | 7 ≤ (SimpleGraph.cycleGraph 7 ⊠ (SimpleGraph.cycleGraph 7)ᶜ).indepNum |
| `ShannonC7.ComplementDuality` | `ShannonC7.complement_duality_bottleneck` | theorem | F.val (cycleGraph 7) < lovaszThetaC7 → lovaszThetaC7Compl < F.val (cycleGraph 7)ᶜ |
| `ShannonC7.ComplementDuality` | `ShannonC7.c7_compl_lovaszTheta_le` | theorem | lovaszTheta (SimpleGraph.cycleGraph 7)ᶜ ≤ lovaszThetaC7Compl |
| `ShannonC7.ComplementDuality` | `ShannonC7.no_functional_le_lovaszC7Compl_beats_c7` | theorem | F.val (cycleGraph 7)ᶜ ≤ lovaszThetaC7Compl → lovaszThetaC7 ≤ F.val (cycleGraph 7) |
| `ShannonC7.ComplementDuality` | `ShannonC7.no_functional_le_lovasz_beats_c7` | theorem | (∀ {V} [Fintype V] [Nonempty V] (G : SimpleGraph V), F.val G ≤ lovaszTheta G) → lovaszThetaC7 ≤ F.val (cycleGraph 7) |
| `ShannonC7.AsymptoticSpectrumProbe` | `ShannonC7.lovaszTheta_lexIndepBlowup` | theorem | 0 < s → lovaszTheta (lexIndepBlowup G s) = (s : ℝ) * lovaszTheta G |
| `ShannonC7.AsymptoticSpectrumProbe` | `ShannonC7.ProjRep.projector_symm` | theorem | (rep.projector v).IsSymm |
| `ShannonC7.AsymptoticSpectrumProbe` | `ShannonC7.ProjRep.projector_idem` | theorem | rep.projector v * rep.projector v = rep.projector v |
| `ShannonC7.AsymptoticSpectrumProbe` | `ShannonC7.ProjRep.projector_trace` | theorem | (rep.projector v).trace = (r : ℝ) |
| `ShannonC7.AsymptoticSpectrumProbe` | `ShannonC7.ProjRep.projector_nonadj_zero` | theorem | u ≠ v → ¬ G.Adj u v → rep.projector u * rep.projector v = 0 |
| `ShannonC7.AsymptoticSpectrumProbe` | `ShannonC7.projRank_ge_fracHaemers` | theorem | ProjRep G d r → fracHaemers ℝ G ≤ (d : ℝ) / (r : ℝ) |
| `ShannonC7.AsymptoticSpectrumProbe` | `ShannonC7.projRank_c7_ge_seven_halves` | theorem | ProjRep (cycleGraph 7) d r → (7 : ℝ) / 2 ≤ (d : ℝ) / (r : ℝ) |
| `ShannonC7.AsymptoticSpectrumProbe` | `ShannonC7.projRank_ge_lovaszTheta` | theorem | ProjRep G d r → lovaszTheta G ≤ (d : ℝ) / (r : ℝ) |
| `ShannonC7.AsymptoticSpectrumProbe` | `ShannonC7.pow_schrijverTheta_eq_of_nonneg_primal` | theorem | LovaszCert G β → X ± PSD/trace-1/edge-zero/primal sum = β⁻¹ → schrijverTheta (strongPow G d) = (β⁻¹)^d ∧ lovaszTheta (strongPow G d) = (β⁻¹)^d |
| `ShannonC7.AsymptoticSpectrumProbe` | `ShannonC7.c7_pow_schrijverTheta_eq` | theorem | schrijverTheta (strongPow (cycleGraph 7) d) = lovaszThetaC7 ^ d |
| `ShannonC7.AsymptoticSpectrumProbe` | `ShannonC7.vrana_vt_simplex_collapse` | theorem | IsVertexTransitive G → (concave, Aut(G)-invariant Φ on the probability simplex) → Φ P ≤ Φ (uniform 1/\|V\|) |
| `ShannonC7.SmallPowers` | `ShannonC7.cycleGraph7_strongPowPi_indepNum_eq` | theorem | (strongPowPi (SimpleGraph.cycleGraph 7) d).indepNum = (strongPow C7 d).indepNum |
| `ShannonC7.SmallPowers` | `ShannonC7.isIndepSet_of_pairwise` | theorem | l.Pairwise (fun u v => ¬ G.Adj u v) → G.IsIndepSet (l.toFinset : Set V) |
| `ShannonC7.SmallPowers` | `ShannonC7.length_le_indepNum_of_list` | theorem | l.Nodup → l.Pairwise (fun u v => ¬ G.Adj u v) → l.length ≤ G.indepNum |
| `ShannonC7.SmallPowers` | `ShannonC7.alpha_c7_pow1` | theorem | (strongPowPi (SimpleGraph.cycleGraph 7) 1).indepNum = 3 |
| `ShannonC7.SmallPowers` | `ShannonC7.alpha_c7_pow2` | theorem | (strongPowPi (SimpleGraph.cycleGraph 7) 2).indepNum = 10 |
| `ShannonC7.SmallPowers` | `ShannonC7.c7Pow3Trie_isIndep / c7Pow3Trie_card` | theorem | c7Pow3Trie.isIndep = true / c7Pow3Trie.card = 33 |
| `ShannonC7.SmallPowers` | `ShannonC7.alpha_c7_pow3_ge` | theorem | 33 ≤ (strongPowPi (SimpleGraph.cycleGraph 7) 3).indepNum |
| `ShannonC7.SmallPowers` | `ShannonC7.c7Pow4Trie_isIndep / c7Pow4Trie_card` | theorem | c7Pow4Trie.isIndep = true / c7Pow4Trie.card = 108 |
| `ShannonC7.SmallPowers` | `ShannonC7.alpha_c7_pow4_ge` | theorem | 108 ≤ (strongPowPi (SimpleGraph.cycleGraph 7) 4).indepNum |
| `ShannonC7.SmallPowers` | `ShannonC7.polakSchrijver367Trie_isIndep / polakSchrijver367Trie_card` | theorem | polakSchrijver367Trie.isIndep = true / polakSchrijver367Trie.card = 367 |
| `ShannonC7.SmallPowers` | `ShannonC7.alpha_c7_pow5_ge_367` | theorem | 367 ≤ (strongPowPi (SimpleGraph.cycleGraph 7) 5).indepNum |
| `ShannonC7.SmallPowers` | `ShannonC7.c7_lower_polak_schrijver` | theorem | 325786596 / 100000000 ≤ shannonCapacity (SimpleGraph.cycleGraph 7) |
| `ShannonC7.SmallPowers` | `ShannonC7.alpha_c7_pow5_ge_343` | theorem | 343 ≤ (strongPowPi (SimpleGraph.cycleGraph 7) 5).indepNum |
| `ShannonC7.SmallPowers` | `ShannonC7.c7_compl_lower_17` | theorem | 17 ^ (1 / 4 : ℝ) ≤ shannonCapacity (SimpleGraph.cycleGraph 7)ᶜ |
| `ShannonC7.FinitePowerUpper` | `ShannonC7.alpha_c7_pow_succ_le` | theorem | 2 * (strongPowPi (cycleGraph 7) (d + 1)).indepNum ≤ 7 * (strongPowPi (cycleGraph 7) d).indepNum |
| `ShannonC7.FinitePowerUpper` | `ShannonC7.alpha_c7_pow_succ_le_div` | theorem | α_d ≤ k → α_{d+1} ≤ (7 * k) / 2 |
| `ShannonC7.FinitePowerUpper` | `ShannonC7.alpha_c7_pow_le_lovasz_pow` | theorem | (α(C7^⊠d) : ℝ) ≤ lovaszThetaC7 ^ d |
| `ShannonC7.FinitePowerUpper` | `ShannonC7.alpha_c7_pow_le_of_rational` | theorem | 3 ≤ q → 0 < q^3 + 7 q^2 - 49 q + 49 → q^d < N + 1 → α_d ≤ N |
| `ShannonC7.FinitePowerUpper` | `ShannonC7.alpha_c7_pow4_le_115` | theorem | (strongPowPi (cycleGraph 7) 4).indepNum ≤ 115 |
| `ShannonC7.FinitePowerUpper` | `ShannonC7.alpha_c7_pow5_le_401` | theorem | (strongPowPi (cycleGraph 7) 5).indepNum ≤ 401 |
| `ShannonC7.FinitePowerUpper` | `ShannonC7.alpha_c7_pow5_le_of_pow4` | theorem | α_4 ≤ k → α_5 ≤ (7 * k) / 2 |
| `ShannonC7.FinitePowerUpper` | `ShannonC7.alpha_c7_pow5_le_392_of_pow4_le_112` | theorem | α_4 ≤ 112 → α_5 ≤ 392 |
| `ShannonC7.FinitePowerUpper` | `ShannonC7.alpha_c7_pow5_le_388_of_pow4_le_111` | theorem | α_4 ≤ 111 → α_5 ≤ 388 |
| `ShannonC7.AlphaC7Cube` | `ShannonC7.alpha_c7_pow3_le` | theorem | (strongPowPi (SimpleGraph.cycleGraph 7) 3).indepNum ≤ 33 |
| `ShannonC7.AlphaC7Cube` | `ShannonC7.alpha_c7_pow3` | theorem | (strongPowPi (SimpleGraph.cycleGraph 7) 3).indepNum = 33 |
| `ShannonC7.AlphaC7Cube` | `ShannonC7.alpha_c7_pow3_ge_cube (private)` | theorem | 33 ≤ (strongPowPi (cycleGraph 7) 3).indepNum |
| `ShannonC7.AlphaC7Quad` | `ShannonC7.alpha_c7_pow4_le_114` | theorem | (strongPowPi (SimpleGraph.cycleGraph 7) 4).indepNum ≤ 114 |
| `ShannonC7.AlphaC7Quad` | `ShannonC7.alpha_c7_pow5_le_399` | theorem | (strongPowPi (SimpleGraph.cycleGraph 7) 5).indepNum ≤ 399 |
| `ShannonC7.AlphaC7Quad` | `ShannonC7.QuadCoreTest.alpha_c7_pow4_le_of_quadSlices (private)` | lemma | (∀ q, q.allLt49 → q.isIndep = true → q.pop ≤ N) → α(C7^⊠4) ≤ N |
| `ShannonC7.AlphaC7Quad` | `ShannonC7.QuadCoreTest.QuadSlices.pop_le_114 (private)` | lemma | q.allLt49 → q.isIndep = true → q.pop ≤ 114 |
| `ShannonC7.Pow6Lower` | `ShannonC7.d6_1109_Trie_isIndep` | theorem | d6_1109_Trie.isIndep = true |
| `ShannonC7.Pow6Lower` | `ShannonC7.d6_1109_Trie_card` | theorem | d6_1109_Trie.card = 1109 |
| `ShannonC7.Pow6Lower` | `ShannonC7.alpha_c7_pow6_ge_1109` | theorem | 1109 ≤ (strongPowPi (SimpleGraph.cycleGraph 7) 6).indepNum |
| `ShannonC7.Pow8Lower` | `ShannonC7.strongPowPiAppendIso` | def/theorem | (strongPowPi G a ⊠ strongPowPi G b) ≃g strongPowPi G (a + b) |
| `ShannonC7.Pow8Lower` | `ShannonC7.strongPow_prod_indepNum_eq_cycleGraph7` | theorem | (strongPow C7 a ⊠ strongPow C7 b).indepNum = (strongPowPi (cycleGraph 7) (a+b)).indepNum |
| `ShannonC7.Pow8Lower` | `ShannonC7.SepFamily.blockUnion_card_le_indepNum` | theorem | blocks.Pairwise sep → (Σ_{(i,j)∈blocks} \|F₁_i\|·\|F₂_j\|) ≤ (G ⊠ H).indepNum |
| `ShannonC7.Pow8Lower` | `ShannonC7.SepFamily.listUnion_card_le_indepNum` | theorem | idxs.Pairwise sep → Σ_{i∈idxs} \|F_i\| ≤ G.indepNum |
| `ShannonC7.Pow8Lower` | `ShannonC7.SepFamily.compose` | def | SepFamily F₁ F₂ rules → SepFamily (G ⊠ H) ι' sep' (with compose_card) |
| `ShannonC7.Pow8Lower` | `ShannonC7.checkBlocks_sound / checkList_sound / checkComposeRules_indep / checkComposeRules_sep / checkTrieFamily / sepFamilyOfTrie7 / sepFamilyOfTrie7_card` | def/theorem | Boolean certificate checkers with soundness theorems, and Trie7 → SepFamily bridges |
| `ShannonC7.Pow8Lower` | `ShannonC7.g5SepFamily_card` | theorem | (g5SepFamily.sets i).card = (g5Tries i).card |
| `ShannonC7.Pow8Lower` | `ShannonC7.alpha_c7_pow8_ge_12119` | theorem | 12119 ≤ (strongPowPi (SimpleGraph.cycleGraph 7) 8).indepNum |
| `ShannonC7.Pow9Lower` | `ShannonC7.alpha_c7_pow9_ge_39652` | theorem | 39652 ≤ (strongPowPi (SimpleGraph.cycleGraph 7) 9).indepNum |
| `ShannonC7.Pow20Lower` | `ShannonC7.g10aSepFamily_card` | theorem | (g10aSepFamily.sets k).card = g10aCard k |
| `ShannonC7.Pow20Lower` | `ShannonC7.alpha_c7_pow10_ge_134753` | theorem | 134753 ≤ (strongPowPi (SimpleGraph.cycleGraph 7) 10).indepNum |
| `ShannonC7.Pow20Lower` | `ShannonC7.alpha_c7_pow20_ge_18184254657` | theorem | 18184254657 ≤ (strongPowPi (SimpleGraph.cycleGraph 7) 20).indepNum |
| `ShannonC7.Pow15to19Lower` | `ShannonC7.alpha_c7_pow15_ge_49496279` | theorem | 49496279 ≤ (strongPowPi (SimpleGraph.cycleGraph 7) 15).indepNum |
| `ShannonC7.Pow15to19Lower` | `ShannonC7.alpha_c7_pow16_ge_150928469` | theorem | 150928469 ≤ (strongPowPi (SimpleGraph.cycleGraph 7) 16).indepNum |
| `ShannonC7.Pow15to19Lower` | `ShannonC7.alpha_c7_pow17_ge_499837158` | theorem | 499837158 ≤ (strongPowPi (SimpleGraph.cycleGraph 7) 17).indepNum |
| `ShannonC7.Pow15to19Lower` | `ShannonC7.alpha_c7_pow18_ge_1638223423` | theorem | 1638223423 ≤ (strongPowPi (SimpleGraph.cycleGraph 7) 18).indepNum |
| `ShannonC7.Pow15to19Lower` | `ShannonC7.alpha_c7_pow19_ge_5352795852` | theorem | 5352795852 ≤ (strongPowPi (SimpleGraph.cycleGraph 7) 19).indepNum |
| `ShannonC7.Pow15to19Lower` | `ShannonC7.alpha_c7_pow2_prod_c5_ge_23` | theorem | 23 ≤ ((strongPowPi (SimpleGraph.cycleGraph 7) 2) ⊠ SimpleGraph.cycleGraph 5).indepNum |
| `ShannonC7.FrontierLower` | `ShannonC7.card_le_indepNum` | theorem | ∀ (g : PartGadget G), g.asymProfile.a ≤ G.indepNum |
| `ShannonC7.FrontierLower` | `ShannonC7.prodStd_asymProfile` | theorem | (g1.prodStd g2).asymProfile = ... |
| `ShannonC7.FrontierLower` | `ShannonC7.prodXupg1_asymProfile` | theorem | (g1.prodXupg1 g2).asymProfile = g1.asymProfile.prodXupg1 g2.asymProfile |
| `ShannonC7.FrontierLower` | `ShannonC7.prodXupg2_asymProfile` | theorem | (g1.prodXupg2 g2).asymProfile = g1.asymProfile.prodXupg2 g2.asymProfile |
| `ShannonC7.FrontierLower` | `ShannonC7.gamma6Pow4_card_le_cycleGraph7_indepNum` | theorem | gamma6Pow4_card_le_cycleGraph7_indepNum : ... ≤ (SimpleGraph.cycleGraph 7).indepNum |
| `ShannonC7.FrontierLower` | `ShannonC7.frontierCard_le_indepNum` | theorem | frontierCard ≤ (strongPowPi (SimpleGraph.cycleGraph 7) 220).indepNum |
| `ShannonC7.FrontierLower` | `ShannonC7.c7_lower_frontier` | theorem | (c7_lower_num : ℝ)/(c7_lower_den : ℝ) ≤ shannonCapacity (SimpleGraph.cycleGraph 7) |
| `ShannonC7.FrontierLower` | `ShannonC7.c7_lower_gt_bpz_v1` | theorem | (3258805369885465 : ℝ)/10^15 < c7_lower_num/c7_lower_den |
| `ShannonC7.PortfolioLower` | `ShannonC7.AuxPartition.upg1FreeJ_cards` | theorem | card identities for the upg1FreeJ auxiliary partition |
| `ShannonC7.PortfolioLower` | `ShannonC7.AuxPartition.exists_upg1FreeJ_iso` | theorem | existence of an isomorphic upgraded PartGadget with a prescribed independent J₂ |
| `ShannonC7.PortfolioLower` | `ShannonC7.gamma6TripleBlock_card` | theorem | cardinality of a Γ₆^⊠3 block |
| `ShannonC7.PortfolioLower` | `ShannonC7.gamma6Pow3_weight_le_indepNum` | theorem | 21-term Γ₆^⊠3 weighted list bound ≤ indepNum |
| `ShannonC7.PortfolioLower` | `ShannonC7.gamma6Pow3_card_le_strongPow_indepNum` | theorem | gamma6Pow3_card ≤ strongPow indepNum |
| `ShannonC7.PortfolioLower` | `ShannonC7.gamma6Pow4_card_le_strongPow_indepNum` | theorem | gamma6Pow4_card ≤ strongPow indepNum |
| `ShannonC7.PortfolioLower` | `ShannonC7.portfolioCard_le_indepNum` | theorem | portfolioCard ≤ (strongPowPi (SimpleGraph.cycleGraph 7) 220).indepNum |
| `ShannonC7.PortfolioLower` | `ShannonC7.c7_lower_portfolio` | theorem | (c7_portfolio_num : ℝ)/(c7_portfolio_den : ℝ) ≤ shannonCapacity (SimpleGraph.cycleGraph 7) |
| `ShannonC7.PortfolioLower` | `ShannonC7.c7_lower_portfolio_gt_frontier` | theorem | frontier < portfolio (both over ℝ) |
| `ShannonC7.TandonDataLower` | `ShannonC7.TandonData.tB5_card` | theorem | tB5.card = 359 (and tS5=8, tPH5=8, tPV5=8, tX05=322, tXH5=26, tXV5=19, tX15=45) |
| `ShannonC7.TandonDataLower` | `ShannonC7.TandonData.tTB5_map_ok` | theorem | trieAll (fun w => tTB5.memBool (T5_fn w)) tB5 = true |
| `ShannonC7.TandonDataLower` | `ShannonC7.TandonData.tTB5_card_eq` | theorem | tTB5.card = tB5.card |
| `ShannonC7.TandonDataLower` | `ShannonC7.TandonData.c2_exact_val_eq` | theorem | ∑ c2_i = 12839823 |
| `ShannonC7.TandonDataLower` | `ShannonC7.TandonData.c4_exact_val_eq` | theorem | ∑ c4_i = 841760069965664 |
| `ShannonC7.TandonDataLower` | `ShannonC7.TandonData.d16_TPH_val_eq` | theorem | dist10_16_hist ... = d16_TPH_val (and similarly for all d16_* tables) |
| `ShannonC7.TandonDataLower` | `ShannonC7.TandonData.d15_TB_val_eq` | theorem | lift15 ... = d15_TB_val (and similarly for all d15_* tables) |
| `ShannonC7.TandonDataLower` | `ShannonC7.TandonData.c2_0_val_eq` | theorem | countAvoid15 d16_TB_val d5_TB5_val = c2_0_val |
| `ShannonC7.TandonDataLower` | `ShannonC7.TandonData.c4_0_val_eq` | theorem | countAvoid30 d15_TB_val d15_TB_val = c4_0_val |
| `ShannonC7.TandonLower` | `ShannonC7.s2aFam_hindep` | theorem | ∀ a, (G_L ⊠ G_R).IsIndepSet (s2aFam R_L R_R a) |
| `ShannonC7.TandonLower` | `ShannonC7.s2aFam_hsep` | theorem | Letter.sep a b = true → Sep (G_L ⊠ G_R) (s2aFam R_L R_R a) (s2aFam R_L R_R b) |
| `ShannonC7.TandonLower` | `ShannonC7.w_s2aProd` | theorem | seven weight formulas for .w after s2aProd |
| `ShannonC7.TandonLower` | `ShannonC7.vec16Eval_eq_sum` | theorem | vec16Eval (Vec16) g = sum of bin_i * g i |
| `ShannonC7.TandonLower` | `ShannonC7.sum_trie_eq_histEval` | theorem | sum over a Trie7 of weights = histEval (histOf t) weight |
| `ShannonC7.TandonLower` | `ShannonC7.countAvoid15_outer` | theorem | outer countAvoid15 evaluation formula |
| `ShannonC7.TandonLower` | `ShannonC7.J10_out_card` | theorem | J10_out.card = ... |
| `ShannonC7.TandonLower` | `ShannonC7.J10_out_indep` | theorem | (strongPowPi C7 10).IsIndepSet J10_out |
| `ShannonC7.TandonLower` | `ShannonC7.J10_out_sep_R10N` | theorem | Sep (strongPowPi C7 10) J10_out (R10.P .N) |
| `ShannonC7.TandonLower` | `ShannonC7.c7_lower_m1_card` | theorem | m620Card ≤ (strongPowPi (SimpleGraph.cycleGraph 7) 620).indepNum |
| `ShannonC7.TandonLower` | `ShannonC7.c7_lower_m1_pow_le` | theorem | c7_lower_num_m1^620 ≤ c7_lower_den_m1^620 * m620Card |
| `ShannonC7.TandonLower` | `ShannonC7.c7_lower_m1` | theorem | (c7_lower_num_m1 : ℝ)/(c7_lower_den_m1 : ℝ) ≤ shannonCapacity (SimpleGraph.cycleGraph 7) |
| `ShannonC7.TandonLower` | `ShannonC7.c7_lower_m1_gt_portfolio` | theorem | portfolio < tandon_m1 |
| `ShannonC7.TandonLower` | `ShannonC7.c7_lower_m1_gt_bpz_v2` | theorem | (3258827985920007 : ℝ)/10^15 < c7_lower_num_m1/c7_lower_den_m1 |
| `ShannonC7.TandonLower` | `ShannonC7.c7_lower_m1_gt_tandon` | theorem | (3258832620353266 : ℝ)/10^15 < c7_lower_num_m1/c7_lower_den_m1 |
| `ShannonC7.TandonLower` | `ShannonC7.c7_lower_m1_sharp` | theorem | c7_lower_den_m1^620 * m620Card < (c7_lower_num_m1 + 1)^620 |
| `ShannonC7.J10ppDataLower` | `ShannonC7.J10ppData.ppMTrie_testBit` | theorem | ppMTrie membership/bitmask test equals the rectangle-index predicate |
| `ShannonC7.J10ppDataLower` | `ShannonC7.J10ppData.T5_keyTrie_ok` | theorem | allVals predicate for the T5 key map holds |
| `ShannonC7.J10ppDataLower` | `ShannonC7.J10ppData.T5_keyTrie_getVal_eq` | theorem | getVal w = expected T5 key (for w in support) |
| `ShannonC7.J10ppDataLower` | `ShannonC7.J10ppData.t5ppRect0_card_eq` | theorem | t5ppRect0.card = (ppRectAt 0).card (and for all 156 rectangles) |
| `ShannonC7.J10ppDataLower` | `ShannonC7.J10ppData.t5ppRect0_map_ok` | theorem | trieAll (fun w => t5ppRect0.memBool (T5_fn w)) (ppRectAt 0) = true (and for all 156) |
| `ShannonC7.J10ppDataLower` | `ShannonC7.J10ppData.dist10_16_hist_pp_eq_pre` | theorem | dist10_16_hist_pp hA hB = dist10_16_hist_pre preA hB |
| `ShannonC7.J10ppDataLower` | `ShannonC7.J10ppData.c4_pp_exact_val_eq` | theorem | ∑ c4_pp_i = 842152880291812 |
| `ShannonC7.J10ppDataLower` | `ShannonC7.J10ppData.c5_pp_exact_val_eq` | theorem | ∑ c5_pp_i = 44533418777857086691200 |
| `ShannonC7.J10ppDataLower` | `ShannonC7.J10ppData.c1_pp_exact_val_eq / c3_pp_exact_val_eq` | theorem | exact C1/C3 histogram totals (header-documented tables) |
| `ShannonC7.ParityPeakDataLower` | `ShannonC7.ParityPeakData.t4B5_card_eq` | theorem | t4B5.card = 359 (and t4S5=8, t4PH5=8, t4PV5=8, t4X05=322, t4XH5=26, t4XV5=19, t4X15=45) |
| `ShannonC7.ParityPeakDataLower` | `ShannonC7.ParityPeakData.t4B5_map_ok` | theorem | trieAll (fun w => t4B5.memBool (T4_fn w)) tB5 = true |
| `ShannonC7.ParityPeakDataLower` | `ShannonC7.ParityPeakData.t4TRect0_card_eq` | theorem | t4TRect0.card = (rectAt 0).card (and for all transformed rectangles) |
| `ShannonC7.ParityPeakDataLower` | `ShannonC7.ParityPeakData.t4TRect0_map_ok` | theorem | trieAll (fun w => t4TRect0.memBool (T4_fn w)) (rectAt 0) = true |
| `ShannonC7.ParityPeakDataLower` | `ShannonC7.ParityPeakData.c5_exact_val_eq` | theorem | ∑ c5_i = 44503522727863088449703 |
| `ShannonC7.ParityPeakDataLower` | `ShannonC7.ParityPeakData.inRects_avoid_X1_sum` | theorem | ∑ over inRects of countInAvoidX1_pair = 104761 |
| `ShannonC7.ParityPeakDataLower` | `ShannonC7.ParityPeakData.d5_sig_rect0_eq` | theorem | dist5_3Trie sig5Bool (rectAt 0) = d5_sig_rect0 (and for all rects) |
| `ShannonC7.ParityPeakDataLower` | `ShannonC7.ParityPeakData.inRects_avoid_X1` | theorem | inRects.all ... = true (boolean avoidance cover) |
| `ShannonC7.ParityPeakLower` | `ShannonC7.rectPi10_pp_indep` | theorem | independence of a 10D ++ rectangle block |
| `ShannonC7.ParityPeakLower` | `ShannonC7.rectPi10_pp_sep` | theorem | pairwise separation of 10D ++ rectangle blocks |
| `ShannonC7.ParityPeakLower` | `ShannonC7.rectPi10_pp_card` | theorem | exact cardinality of a 10D ++ rectangle block |
| `ShannonC7.ParityPeakLower` | `ShannonC7.J10pp_out_card` | theorem | J10pp_out.card = ... |
| `ShannonC7.ParityPeakLower` | `ShannonC7.J10pp_out_indep` | theorem | (strongPowPi C7 10).IsIndepSet J10pp_out |
| `ShannonC7.ParityPeakLower` | `ShannonC7.J10pp_out_sep_R10N` | theorem | Sep ... J10pp_out (R10.P .N) |
| `ShannonC7.ParityPeakLower` | `ShannonC7.sum_T10_pp_J10_out` | theorem | T10_pp histogram sum = ... |
| `ShannonC7.ParityPeakLower` | `ShannonC7.sum_T15_pp_P_B` | theorem | T15_pp histogram sum on letter B = ... |
| `ShannonC7.ParityPeakLower` | `ShannonC7.c7_lower_parity_peak_card` | theorem | m660Card ≤ (strongPowPi C7 660).indepNum |
| `ShannonC7.ParityPeakLower` | `ShannonC7.shannon_capacity_c7_lower_parity_peak` | theorem | (c7_lower_num_parity_peak : ℝ)/(c7_lower_den_parity_peak : ℝ) ≤ shannonCapacity (SimpleGraph.cycleGraph 7) |
| `ShannonC7.ParityPeakLower` | `ShannonC7.c7_lower_parity_peak_gt_m1` | theorem | tandon_m1 < parity_peak |
| `ShannonC7.ParityPeakLower` | `ShannonC7.c7_lower_parity_peak_gt_bundle_m660` | theorem | (3258838085571600 : ℝ)/10^15 < parity_peak |
| `ShannonC7.ParityPeakLower` | `ShannonC7.c7_lower_parity_peak_sharp` | theorem | den^660 * m660Card < (num+1)^660 |
| `ShannonC7.W2BJ10Data` | `ShannonC7.W2BJ10Data.w2bRectAt_indep` | theorem | i < 152 → (w2bRectAt i).isIndep = true |
| `ShannonC7.W2BJ10Data` | `ShannonC7.W2BJ10Data.w2bMTrie_testBit` | theorem | w2bMTrie membership/bitmask equals the W2B rectangle-index predicate |
| `ShannonC7.W2BJ10Data` | `ShannonC7.W2BJ10Data.T5_w2b_keyTrie_ok` | theorem | allVals predicate for T5_w2b_keyTrie holds |
| `ShannonC7.W2BJ10Data` | `ShannonC7.W2BJ10Data.T5_w2b_keyTrie_getVal_eq` | theorem | getVal w = expected W2B T5 key |
| `ShannonC7.W2BJ10Data` | `ShannonC7.W2BJ10Data.c4_w2b_exact_val_eq` | theorem | ∑ c4_w2b_i = 842153256554016 |
| `ShannonC7.W2BJ10Data` | `ShannonC7.W2BJ10Data.c5_w2b_exact_val_eq` | theorem | ∑ c5_w2b_i = 44533437908687626600716 |
| `ShannonC7.W2BJ10Data` | `ShannonC7.W2BJ10Data.c21_w2b_exact_val_eq` | theorem | ∑ c21_w2b_i = exact 45D avoid count |
| `ShannonC7.W2BJ10Data` | `ShannonC7.W2BJ10Data.d15_JJ_w2b_B_val_eq` | theorem | lift15 ... = d15_JJ_w2b_B_val (and for all letters) |
| `ShannonC7.W2BJ15Data` | `ShannonC7.W2BJ15Data.j15Blocks_bound` | theorem | ∀ b ∈ j15Blocks, b.1<15 ∧ b.2.1<15 ∧ b.2.2<15 |
| `ShannonC7.W2BJ15Data` | `ShannonC7.W2BJ15Data.j15Blocks_disj` | theorem | blocksListPairwiseDisj j15Blocks = true |
| `ShannonC7.W2BJ15Data` | `ShannonC7.W2BJ15Data.j15Blocks_card_sum` | theorem | ∑ block cardinalities = 49496279 |
| `ShannonC7.W2BJ15Data` | `ShannonC7.W2BJ15Data.J15_w2b_indep` | theorem | (strongPowPi C7 15).IsIndepSet J15_w2b |
| `ShannonC7.W2BJ15Data` | `ShannonC7.W2BJ15Data.J15_w2b_out_indep` | theorem | (strongPowPi C7 15).IsIndepSet J15_w2b_out |
| `ShannonC7.W2BJ15Data` | `ShannonC7.W2BJ15Data.J15_w2b_out_sep_R15N` | theorem | Sep (strongPowPi C7 15) J15_w2b_out (R15_AX.P .N) |
| `ShannonC7.W2BJ15Data` | `ShannonC7.W2BJ15Data.J15_w2b_out_card` | theorem | J15_w2b_out.card = 12843088 |
| `ShannonC7.W2BJ15Data` | `ShannonC7.W2BJ15Data.J15_w2b_in_card` | theorem | J15_w2b_in.card = 36653191 |
| `ShannonC7.W2BJ15Data` | `ShannonC7.W2BJ15Data.d0At_eq` | theorem | dist5_3Trie sig5Bool (t0G15At i) = d0At i |
| `ShannonC7.W2BJ15Data` | `ShannonC7.W2BJ15Data.d4At_eq` | theorem | dist5_3Trie sig5Bool (t4G15At i) = d4At i |
| `ShannonC7.W2BJ15Data` | `ShannonC7.W2BJ15Data.eval_countAvoid15_3_prod` | theorem | product evaluation of countAvoid15 on three factor tries |
| `ShannonC7.W2BJ15Data` | `ShannonC7.W2BJ15Data.sum_biUnion_blockPi15_map_T15_w2b` | theorem | biUnion of Γ₁₅³ blocks after (T0,T4,T4) has the claimed size |
| `ShannonC7.W2BLower` | `ShannonC7.rectPi10_w2b_indep` | theorem | independence of a 10D W2B rectangle block |
| `ShannonC7.W2BLower` | `ShannonC7.rectPi10_w2b_sep` | theorem | pairwise separation of 10D W2B rectangle blocks |
| `ShannonC7.W2BLower` | `ShannonC7.J10w2b_out_card` | theorem | J10w2b_out.card = ... |
| `ShannonC7.W2BLower` | `ShannonC7.sum_T10_w2b_J10_out` | theorem | T10_w2b histogram sum on J10w2b_out = ... |
| `ShannonC7.W2BLower` | `ShannonC7.sum_T15_w2b_P_B` | theorem | T15_w2b histogram sum on letter B = ... |
| `ShannonC7.W2BLower` | `ShannonC7.idx30Of4_eq_sig30Pi_w2b` | theorem | idx30Of4 signature equals sig30Pi_w2b |
| `ShannonC7.W2BLower` | `ShannonC7.J45_w2b_out_card` | theorem | J45_w2b_out.card = ... |
| `ShannonC7.W2BLower` | `ShannonC7.c7_lower_w2b_card` | theorem | m660Card_w2b ≤ (strongPowPi C7 660).indepNum |
| `ShannonC7.W2BLower` | `ShannonC7.shannon_capacity_c7_lower_w2b` | theorem | (c7_lower_num_w2b : ℝ)/(c7_lower_den_w2b : ℝ) ≤ shannonCapacity (SimpleGraph.cycleGraph 7) |
| `ShannonC7.W2BLower` | `ShannonC7.c7_lower_w2b_gt_parity_peak` | theorem | parity_peak < w2b |
| `ShannonC7.W2BLower` | `ShannonC7.c7_lower_w2b_sharp` | theorem | den^660 * m660Card_w2b < (num+1)^660 |
| `ShannonC7.S3bJ45Lower` | `ShannonC7.C21List_sep_ok` | theorem | c21PairwiseSep C21List = true |
| `ShannonC7.S3bJ45Lower` | `ShannonC7.block45_c21_indep` | theorem | (strongPowPi C7 45).IsIndepSet (block45_c21 w) |
| `ShannonC7.S3bJ45Lower` | `ShannonC7.block45_c21_sep` | theorem | word3Sep u v → Sep (strongPowPi C7 45) (block45_c21 u) (block45_c21 v) |
| `ShannonC7.S3bJ45Lower` | `ShannonC7.block45_c21_card` | theorem | card of block45_c21 w = ... |
| `ShannonC7.S3bJ45Lower` | `ShannonC7.J45_C21_raw_card` | theorem | J45_C21_raw.card = 121977107319906017802671 |
| `ShannonC7.S3bJ45Lower` | `ShannonC7.J45_C21_out_card` | theorem | J45_C21_out.card = 44530273667449530095796 |
| `ShannonC7.S3bJ45Lower` | `ShannonC7.c7_lower_s3b_card` | theorem | m330Card_s3b ≤ (strongPowPi C7 330).indepNum |
| `ShannonC7.S3bJ45Lower` | `ShannonC7.shannon_capacity_c7_lower_s3b` | theorem | (c7_lower_num_s3b : ℝ)/(c7_lower_den_s3b : ℝ) ≤ shannonCapacity (SimpleGraph.cycleGraph 7) |
| `ShannonC7.S3bJ45Lower` | `ShannonC7.c7_lower_s3b_gt_w2b` | theorem | w2b < s3b |
| `ShannonC7.S3bJ45Lower` | `ShannonC7.c7_lower_s3b_sharp` | theorem | den^330 * m330Card_s3b < (num+1)^330 |
| `ShannonC7.Wave18Data` | `ShannonC7.Wave18Data.t32B5_card_eq` | theorem | t32B5.card = tB5.card (and for all T32 base tables) |
| `ShannonC7.Wave18Data` | `ShannonC7.Wave18Data.t32B5_map_ok` | theorem | trieAll (fun w => t32B5.memBool (T32_fn w)) tB5 = true |
| `ShannonC7.Wave18Data` | `ShannonC7.Wave18Data.d5_T32_B5_val_eq` | theorem | dist5_3List t32B5 = d5_T32_B5_val (and for all T32/T4 vectors) |
| `ShannonC7.Wave18Data` | `ShannonC7.Wave18Data.t4w2bRect0_card_eq` | theorem | t4w2bRect0.card = w2bRect0.card (and for all 152) |
| `ShannonC7.Wave18Data` | `ShannonC7.Wave18Data.t4w2bRect0_map_ok` | theorem | trieAll (fun w => t4w2bRect0.memBool (T4_fn w)) w2bRect0 = true (and for all 152) |
| `ShannonC7.Wave18Data` | `ShannonC7.Wave18Data.d15_JJ_444_B_val_eq` | theorem | lift15 ... = d15_JJ_444_B_val (and for all letters/vectors) |
| `ShannonC7.Wave18Data` | `ShannonC7.Wave18Data.d15_JJ_5532_B_val_eq` | theorem | lift15 ... = d15_JJ_5532_B_val (and for all letters/vectors) |
| `ShannonC7.Wave18Data` | `ShannonC7.Wave18Data.c21_w18_exact_val_eq` | theorem | ∑ c21_w18_i = exact 45D C21 count |
| `ShannonC7.Wave18Lower` | `ShannonC7.sum_T10_T4_w2b_J10_out` | theorem | T10_T4 histogram sum on J10_out = ... |
| `ShannonC7.Wave18Lower` | `ShannonC7.sum_T15_JJ_444_P_B` | theorem | T15_JJ_444 letter-B histogram sum = ... |
| `ShannonC7.Wave18Lower` | `ShannonC7.sum_T15_het_5532_P_B` | theorem | T15_het_5532 letter-B histogram sum = ... |
| `ShannonC7.Wave18Lower` | `ShannonC7.sum_T15_JJ_5532_P_B` | theorem | T15_JJ_5532 letter-B histogram sum = ... |
| `ShannonC7.Wave18Lower` | `ShannonC7.J45_w18_indep` | theorem | (strongPowPi C7 45).IsIndepSet J45_w18 |
| `ShannonC7.Wave18Lower` | `ShannonC7.J45_w18_card` | theorem | J45_w18.card = 121977107319906017802671 |
| `ShannonC7.Wave18Lower` | `ShannonC7.J45_w18_out_card` | theorem | J45_w18_out.card = 44535970210648602319904 |
| `ShannonC7.Wave18Lower` | `ShannonC7.J45_w18_in_card` | theorem | J45_w18_in.card = 77441137109257415482767 |
| `ShannonC7.Wave18Lower` | `ShannonC7.c7_lower_w18_card` | theorem | m330Card_w18 ≤ (strongPowPi C7 330).indepNum |
| `ShannonC7.Wave18Lower` | `ShannonC7.shannon_capacity_c7_lower_w18` | theorem | (c7_lower_num_w18 : ℝ)/(c7_lower_den_w18 : ℝ) ≤ shannonCapacity (SimpleGraph.cycleGraph 7) |
| `ShannonC7.Wave18Lower` | `ShannonC7.c7_lower_w18_gt_s3b` | theorem | s3b < w18 |
| `ShannonC7.Wave18Lower` | `ShannonC7.c7_lower_w18_sharp` | theorem | den^330 * m330Card_w18 < (num+1)^330 |
| `ShannonC7.Wave20Lower` | `ShannonC7.sum_T15_JJ_4432_P_B` | theorem | T15_JJ_4432 letter-B sum = ... |
| `ShannonC7.Wave20Lower` | `ShannonC7.J30_w20_indep` | theorem | (strongPowPi C7 30).IsIndepSet J30_w20 |
| `ShannonC7.Wave20Lower` | `ShannonC7.J30_w20_card` | theorem | J30_w20.card = 2455726444728097 |
| `ShannonC7.Wave20Lower` | `ShannonC7.J30_w20_out_card` | theorem | J30_w20_out.card = 842153910191228 |
| `ShannonC7.Wave20Lower` | `ShannonC7.J30_w20_in_card` | theorem | J30_w20_in.card = 1613572534536869 |
| `ShannonC7.Wave20Lower` | `ShannonC7.c7_lower_w20_card` | theorem | m330Card_w20 ≤ (strongPowPi C7 330).indepNum |
| `ShannonC7.Wave20Lower` | `ShannonC7.shannon_capacity_c7_lower_w20` | theorem | (c7_lower_num_w20 : ℝ)/(c7_lower_den_w20 : ℝ) ≤ shannonCapacity (SimpleGraph.cycleGraph 7) |
| `ShannonC7.Wave20Lower` | `ShannonC7.c7_lower_w20_gt_w18` | theorem | w18 < w20 |
| `ShannonC7.Wave20Lower` | `ShannonC7.c7_lower_w20_sharp` | theorem | den^330 * m330Card_w20 < (num+1)^330 |
| `ShannonC7.Wave21Lower` | `ShannonC7.block30_c21_w21_indep` | theorem | (strongPowPi C7 30).IsIndepSet (block30_c21_w21 w) |
| `ShannonC7.Wave21Lower` | `ShannonC7.block30_c21_w21_sep` | theorem | word3Sep u v → Sep ... (block30_c21_w21 u) (block30_c21_w21 v) |
| `ShannonC7.Wave21Lower` | `ShannonC7.block30_c21_w21_card` | theorem | card of block30_c21_w21 w = ... |
| `ShannonC7.Wave21Lower` | `ShannonC7.J30_w21_raw_card` | theorem | J30_w21_raw.card = ... |
| `ShannonC7.Wave21Lower` | `ShannonC7.J30_w21_out_card` | theorem | J30_w21_out.card = 842167111246522 |
| `ShannonC7.Wave21Lower` | `ShannonC7.J30_w21_in_card` | theorem | J30_w21_in.card = 1613785260136422 |
| `ShannonC7.Wave21Lower` | `ShannonC7.c7_lower_w21_card` | theorem | m330Card_w21 ≤ (strongPowPi C7 330).indepNum |
| `ShannonC7.Wave21Lower` | `ShannonC7.shannon_capacity_c7_lower_w21` | theorem | (c7_lower_num_w21 : ℝ)/(c7_lower_den_w21 : ℝ) ≤ shannonCapacity (SimpleGraph.cycleGraph 7) |
| `ShannonC7.Wave21Lower` | `ShannonC7.c7_lower_w21_gt_w20` | theorem | w20 < w21 |
| `ShannonC7.Wave21Lower` | `ShannonC7.c7_lower_w21_sharp` | theorem | den^330 * m330Card_w21 < (num+1)^330 |
| `ShannonC7.Wave22Lower` | `ShannonC7.v_w2b_out_swap_0_eq` | theorem | Vec16 swapped-table equality for J10_out (and for all v_w2b_*_swap_* tables) |
| `ShannonC7.Wave22Lower` | `ShannonC7.sum_T10_swap_w2b_J10_out` | theorem | T10_swap histogram sum on J10_out = ... |
| `ShannonC7.Wave22Lower` | `ShannonC7.sum_T15_JJ_5532_swap_P_B` | theorem | T15_JJ_5532_swap letter-B sum = ... |
| `ShannonC7.Wave22Lower` | `ShannonC7.J45_w22_indep` | theorem | (strongPowPi C7 45).IsIndepSet J45_w22 |
| `ShannonC7.Wave22Lower` | `ShannonC7.J45_w22_card` | theorem | J45_w22.card = 121977107319906017802671 |
| `ShannonC7.Wave22Lower` | `ShannonC7.J45_w22_out_card` | theorem | J45_w22_out.card = 44539736149698788371348 |
| `ShannonC7.Wave22Lower` | `ShannonC7.J45_w22_in_card` | theorem | J45_w22_in.card = 77437371170207229431323 |
| `ShannonC7.Wave22Lower` | `ShannonC7.c7_lower_w22_card` | theorem | m330Card_w22 ≤ (strongPowPi C7 330).indepNum |
| `ShannonC7.Wave22Lower` | `ShannonC7.shannon_capacity_c7_lower_w22` | theorem | (c7_lower_num_w22 : ℝ)/(c7_lower_den_w22 : ℝ) ≤ shannonCapacity (SimpleGraph.cycleGraph 7) |
| `ShannonC7.Wave22Lower` | `ShannonC7.c7_lower_w22_gt_w21` | theorem | w21 < w22 |
| `ShannonC7.Wave22Lower` | `ShannonC7.c7_lower_w22_sharp` | theorem | den^330 * m330Card_w22 < (num+1)^330 |
| `ShannonC7.Wave23Lower` | `ShannonC7.block30_c21_w23_indep` | theorem | (strongPowPi C7 30).IsIndepSet (block30_c21_w23 w) |
| `ShannonC7.Wave23Lower` | `ShannonC7.block30_c21_w23_sep` | theorem | word3Sep u v → Sep ... (block30_c21_w23 u) (block30_c21_w23 v) |
| `ShannonC7.Wave23Lower` | `ShannonC7.block30_c21_w23_card` | theorem | exact cardinality of a Wave23 30D block |
| `ShannonC7.Wave23Lower` | `ShannonC7.J30_w23_out_card` | theorem | J30_w23_out.card = 842169415054938 |
| `ShannonC7.Wave23Lower` | `ShannonC7.block45_c21_w23_indep` | theorem | (strongPowPi C7 45).IsIndepSet (block45_c21_w23 w) |
| `ShannonC7.Wave23Lower` | `ShannonC7.block45_c21_w23_sep` | theorem | word3Sep u v → Sep ... (block45_c21_w23 u) (block45_c21_w23 v) |
| `ShannonC7.Wave23Lower` | `ShannonC7.block45_c21_w23_card` | theorem | exact cardinality of a Wave23 45D block |
| `ShannonC7.Wave23Lower` | `ShannonC7.J45_w23_out_card` | theorem | J45_w23_out.card = 44539736433323312868774 |
| `ShannonC7.Wave23Lower` | `ShannonC7.c7_lower_w23_card` | theorem | m330Card_w23 ≤ (strongPowPi C7 330).indepNum |
| `ShannonC7.Wave23Lower` | `ShannonC7.shannon_capacity_c7_lower_w23` | theorem | (c7_lower_num_w23 : ℝ)/(c7_lower_den_w23 : ℝ) ≤ shannonCapacity (SimpleGraph.cycleGraph 7) |
| `ShannonC7.Wave23Lower` | `ShannonC7.c7_lower_w23_gt_w22` | theorem | w22 < w23 |
| `ShannonC7.Wave23Lower` | `ShannonC7.c7_lower_w23_sharp` | theorem | den^330 * m330Card_w23 < (num+1)^330 |
| `ShannonC7.Wave23Lower` | `ShannonC7.c7_lower_w23_tight` | theorem | tightness of the Wave23 rational root |
| `ShannonC7.Wave24Lower` | `ShannonC7.J20_w24_out_card` | theorem | J20_w24_out.card = 5416543392 |
| `ShannonC7.Wave24Lower` | `ShannonC7.J30_w24_out_card` | theorem | J30_w24_out.card = 841392805134096 |
| `ShannonC7.Wave24Lower` | `ShannonC7.J45_w24_out_card` | theorem | J45_w24_out.card = 44501627003646149809618 |
| `ShannonC7.Wave24Lower` | `ShannonC7.J20_w24_indep` | theorem | (strongPowPi C7 20).IsIndepSet J20_w24 |
| `ShannonC7.Wave24Lower` | `ShannonC7.J30_w24_indep` | theorem | (strongPowPi C7 30).IsIndepSet J30_w24 |
| `ShannonC7.Wave24Lower` | `ShannonC7.J45_w24_indep` | theorem | (strongPowPi C7 45).IsIndepSet J45_w24 |
| `ShannonC7.Wave24Lower` | `ShannonC7.c7_lower_w24_card` | theorem | m330Card_w24 ≤ (strongPowPi C7 330).indepNum |
| `ShannonC7.Wave24Lower` | `ShannonC7.shannon_capacity_c7_lower_w24` | theorem | (c7_lower_num_w24 : ℝ)/(c7_lower_den_w24 : ℝ) ≤ shannonCapacity (SimpleGraph.cycleGraph 7) |
| `ShannonC7.Wave24Lower` | `ShannonC7.c7_lower_w24_gt_w23` | theorem | w23 < w24 |
| `ShannonC7.Wave24Lower` | `ShannonC7.c7_lower_w24_sharp` | theorem | den^330 * m330Card_w24 < (num+1)^330 |
| `ShannonC7.Wave24Lower` | `ShannonC7.c7_lower_w24_tight` | theorem | tightness of the Wave24 rational root |
| `ShannonC7.Wave25Lower` | `ShannonC7.block45_c21_w25_indep` | theorem | (strongPowPi C7 45).IsIndepSet (block45_c21_w25 w) |
| `ShannonC7.Wave25Lower` | `ShannonC7.block45_c21_w25_sep` | theorem | word3Sep u v → Sep ... (block45_c21_w25 u) (block45_c21_w25 v) |
| `ShannonC7.Wave25Lower` | `ShannonC7.block45_c21_w25_card` | theorem | exact cardinality of a Wave25 45D block |
| `ShannonC7.Wave25Lower` | `ShannonC7.J45_w25_indep` | theorem | (strongPowPi C7 45).IsIndepSet J45_w25 |
| `ShannonC7.Wave25Lower` | `ShannonC7.J45_w25_card` | theorem | J45_w25.card = 121977107319906017802671 |
| `ShannonC7.Wave25Lower` | `ShannonC7.J45_w25_out_card` | theorem | J45_w25_out.card = 44507301201847525884338 |
| `ShannonC7.Wave25Lower` | `ShannonC7.c7_lower_w25_card` | theorem | m330Card_w25 ≤ (strongPowPi C7 330).indepNum |
| `ShannonC7.Wave25Lower` | `ShannonC7.shannon_capacity_c7_lower_w25` | theorem | (c7_lower_num_w25 : ℝ)/(c7_lower_den_w25 : ℝ) ≤ shannonCapacity (SimpleGraph.cycleGraph 7) |
| `ShannonC7.Wave25Lower` | `ShannonC7.c7_lower_w25_gt_w24` | theorem | w24 < w25 |
| `ShannonC7.Wave25Lower` | `ShannonC7.c7_lower_w25_sharp` | theorem | den^330 * m330Card_w25 < (num+1)^330 |
| `ShannonC7.Wave25Lower` | `ShannonC7.c7_lower_w25_tight` | theorem | tightness of the Wave25 rational root |
| `ShannonC7.Wave26Lower` | `ShannonC7.Vec4.eval_conv` | theorem | (a.conv b).eval g = a.eval (fun u => b.eval (fun v => g (idx30Of4 u v))) |
| `ShannonC7.Wave26Lower` | `ShannonC7.Vec4.eval_avoid` | theorem | a.eval (fun s => if s<2 then 1 else 0) = a.avoid |
| `ShannonC7.Wave26Lower` | `ShannonC7.sigR_s2aProd` | theorem | sigR (s2aProd R_L R_R) x = idx30Of4 (sigR R_L ..) (sigR R_R ..) |
| `ShannonC7.Wave26Lower` | `ShannonC7.alpha_c7_pow20_ge_18184849857` | theorem | 18184849857 ≤ (strongPowPi (SimpleGraph.cycleGraph 7) 20).indepNum |
| `ShannonC7.Wave26Lower` | `ShannonC7.alpha_c7_pow20_w26_gt_pow20` | theorem | (18184254657 : ℕ) < 18184849857 |
| `ShannonC7.Wave26Lower` | `ShannonC7.J20_w26_out_card` | theorem | J20_w26_out.card = 5417458344 |
| `ShannonC7.Wave26Lower` | `ShannonC7.J25_w26_out_card` | theorem | J25_w26_out.card = 2168581262535 |
| `ShannonC7.Wave26Lower` | `ShannonC7.J35_w26_out_card` | theorem | J35_w26_out.card = 319815425606940743 |
| `ShannonC7.Wave26Lower` | `ShannonC7.J40_w26_out_card` | theorem | J40_w26_out.card = 119862784795595905616 |
| `ShannonC7.Wave26Lower` | `ShannonC7.J45_p_w26_out_card` | theorem | J45_p_w26_out.card = 44469199701243452198295 |
| `ShannonC7.Wave26Lower` | `ShannonC7.c7_lower_w26_card` | theorem | m340Card_w26 ≤ (strongPowPi C7 340).indepNum |
| `ShannonC7.Wave26Lower` | `ShannonC7.shannon_capacity_c7_lower_w26` | theorem | (c7_lower_num_w26 : ℝ)/(c7_lower_den_w26 : ℝ) ≤ shannonCapacity (SimpleGraph.cycleGraph 7) |
| `ShannonC7.Wave26Lower` | `ShannonC7.c7_lower_w26_gt_w25` | theorem | w25 < w26 |
| `ShannonC7.Wave26Lower` | `ShannonC7.c7_lower_w26_sharp` | theorem | den^340 * m340Card_w26 < (num+1)^340 |
| `ShannonC7.Wave26Lower` | `ShannonC7.c7_lower_w26_tight` | theorem | tightness of the Wave26 rational root |
| `ShannonC7.ConicSubmultCollapse` | `ShannonC7.tensor_closed_copositive_collapse` | theorem | ∀ {n} (B : Fin n → Fin n → ℝ), (∀ w ≥ 0, 0 ≤ ∑ a b i j, w a i * (Z_E2 a b * B i j) * w b j) → (∀ v, 0 ≤ ∑ i j, v i * B i j * v j) ∧ (symmPart B).PosSemidef |
| `ShannonC7.ConicSubmultCollapse` | `ShannonC7.tensor_closed_copositive_collapse_matrix` | theorem | B.IsSymm → IsCopositiveMatrix (Matrix.of Z_E2 ⊗ₖ B) → B.PosSemidef |
| `ShannonC7.ConicSubmultCollapse` | `ShannonC7.lovaszTheta_c7_eq` | theorem | lovaszTheta (SimpleGraph.cycleGraph 7) = lovaszThetaC7 |
| `ShannonC7.ConicSubmultCollapse` | `ShannonC7.lovaszTheta_le_of_psd_slack` | theorem | M.IsSymm → (∀ i, M i i ≤ t) → (∀ i j, i ≠ j → ¬ G.Adj i j → M i j = 0) → (M - J).PosSemidef → lovaszTheta G ≤ t |
| `ShannonC7.ConicSubmultCollapse` | `ShannonC7.conic_family_collapse_ge_lovasz` | theorem | F : TensorClosedCopositiveFamily, M diag ≤ t, M zero on non-edges, M - J ∈ F ⇒ (M - J).PosSemidef ∧ lovaszTheta G ≤ t |
| `ShannonC7.ConicSubmultCollapse` | `ShannonC7.conic_family_collapse_c7_ge_lovasz` | theorem | F : TensorClosedCopositiveFamily, M : Matrix (Fin 7) (Fin 7) ℝ with M diag ≤ t, zero on C7 non-edges, M - J ∈ F(7) ⇒ lovaszThetaC7 ≤ t |
| `ShannonC7.ConicSubmultCollapse` | `ShannonC7.a3_psd_plus_nn_copositive` | theorem | IsCopositiveFn A3 |
| `ShannonC7.ConicSubmultCollapse` | `ShannonC7.a3_kronecker_not_copositive` | theorem | ¬ IsCopositiveMatrix (Matrix.of A3 ⊗ₖ Matrix.of A3) |
| `ShannonC7.ConicSubmultCollapse` | `ShannonC7.a3_kronecker_simplex_witness` | theorem | ∃ w : Fin 3 × Fin 3 → ℝ, (∀ p, 0 ≤ w p) ∧ (∑ p, w p = 1) ∧ star w ⬝ᵥ (A3 ⊗ A3).mulVec w = -1/3 |
| `ShannonC7.ConicSubmultCollapse` | `ShannonC7.tensor_power_copositive_iff` | theorem | M.IsSymm → ((∀ k ≥ 1, IsCopositivePower M k) ↔ (M.PosSemidef ∨ ∀ i j, 0 ≤ M i j)) |
| `ShannonC7.ConicSubmultCollapse` | `ShannonC7.fitting_all_tensor_powers_copositive_ge_lovasz` | theorem | G with non-edge u0 v0, M symmetric, M diag ≤ t, zero on non-edges, all powers of M - J copositive ⇒ (M - J).PosSemidef ∧ lovaszTheta G ≤ t |
| `ShannonC7.ConicSubmultCollapse` | `ShannonC7.c7_fitting_all_tensor_powers_copositive_ge_lovasz` | theorem | C7 version: M : Matrix (Fin 7) (Fin 7) ℝ with M.IsSymm, diag ≤ t, zero on C7 non-edges, all (M-J)^{⊗ k} copositive ⇒ lovaszThetaC7 ≤ t |
| `ShannonC7.ConicSubmultCollapse` | `ShannonC7.asymmetric_tensor_power_copositive_collapse` | theorem | ∀ k ≥ 1, IsCopositivePower M k → (symmPartMatrix M).PosSemidef ∨ (∀ i j, 0 ≤ M i j) |
| `ShannonC7.ConicSubmultCollapse` | `ShannonC7.asymmetric_fitting_all_tensor_powers_copositive_ge_lovasz` | theorem | General-graph asymmetric fitting-slack version ⇒ (symmPartMatrix (M - J)).PosSemidef ∧ lovaszTheta G ≤ t |
| `ShannonC7.ConicSubmultCollapse` | `ShannonC7.c7_asymmetric_fitting_all_tensor_powers_copositive_ge_lovasz` | theorem | C7 asymmetric version ⇒ lovaszThetaC7 ≤ t |
| `ShannonC7.HigherOrderPartitionRank` | `ShannonC7.IsSliceRankOne.isPartitionRankOne` | theorem | 2 ≤ m → IsSliceRankOne m P → IsPartitionRankOne m P |
| `ShannonC7.HigherOrderPartitionRank` | `ShannonC7.HasSliceRankLe.hasPartitionRankLe` | theorem | 2 ≤ m → HasSliceRankLe m T k → HasPartitionRankLe m T k |
| `ShannonC7.HigherOrderPartitionRank` | `ShannonC7.cliqueTensor_partitionRank_le_minrank_infinite` | theorem | ∀ {V F} [Fintype V] [Field F] [Infinite F] {G} {T : (Fin (m+2) → V) → F} {k}, IsCliqueTensor G (m+2) T → HasPartitionRankLe (m+2) T k → ∃ M : Matrix V V F, IsFittingMatrix G M ∧ M.rank ≤ k |
| `ShannonC7.HigherOrderPartitionRank` | `ShannonC7.cliqueTensor_partitionRank_ge_minrank_algClosure` | theorem | {V F} [Fintype V] [Field F] {G} {m} (hm : 2 ≤ m) {T : (Fin m → V) → F}, IsCliqueTensor G m T → HasPartitionRankLe m T k → ∃ M : Matrix V V (AlgebraicClosure F), IsFittingMatrix G M ∧ M.rank ≤ k |
| `ShannonC7.HigherOrderPartitionRank` | `ShannonC7.cliqueTensor_sliceRank_ge_minrank_algClosure` | theorem | Same hypotheses with HasSliceRankLe m T k; conclusion ∃ fitting matrix over AlgebraicClosure F with rank ≤ k |
| `ShannonC7.HigherOrderPartitionRank` | `ShannonC7.c7_cliqueTensor_partitionRank_ge_four` | theorem | 2 ≤ m → IsCliqueTensor (cycleGraph 7) m T → HasPartitionRankLe m T k → 4 ≤ k |
| `ShannonC7.HigherOrderPartitionRank` | `ShannonC7.c7_cliqueTensor_sliceRank_ge_four` | theorem | Same with HasSliceRankLe m T k → 4 ≤ k |
| `ShannonC7.HigherOrderPartitionRank` | `ShannonC7.c7_pow2_cliqueTensor_partitionRank_ge_twelve` | theorem | 2 ≤ m → IsCliqueTensor (strongPowPi (cycleGraph 7) 2) m T → HasPartitionRankLe m T k → 12 ≤ k |
| `ShannonC7.HigherOrderPartitionRank` | `ShannonC7.c7_pow2_cliqueTensor_sliceRank_ge_twelve` | theorem | Same with HasSliceRankLe m T k → 12 ≤ k |
| `ShannonC7.HigherOrderPartitionRank` | `ShannonC7.c7_pow3_cliqueTensor_partitionRank_ge_thirtyfive` | theorem | 2 ≤ m → IsCliqueTensor (strongPowPi (cycleGraph 7) 3) m T → HasPartitionRankLe m T k → 35 ≤ k |
| `ShannonC7.HigherOrderPartitionRank` | `ShannonC7.c7_pow3_cliqueTensor_sliceRank_ge_thirtyfive` | theorem | Same with HasSliceRankLe m T k → 35 ≤ k |
| `ShannonC7.SheafAndSFTBarriers` | `ShannonC7.sheaf_block_psd_lovasz_collapse` | theorem | [Fintype V] [Nonempty V] (G : SimpleGraph V) {r} (hr : 0 < r) (M : Matrix (V × Fin r) (V × Fin r) ℝ) (t : ℝ), M.PosSemidef → (zero non-adjacent blocks) → (∀ v, ∑ a, M (v,a) (v,a) ≤ r) → (t • M - (1 : Matrix V V ℝ) ⊗ₖ (1 : Matrix (Fin r) (Fin r) ℝ)).PosSemidef → lovaszTheta G ≤ t |
| `ShannonC7.SheafAndSFTBarriers` | `ShannonC7.octonion_nonassoc_witness` | theorem | octMul (octMul (octBasis 1) (octBasis 2)) (octBasis 3) ≠ octMul (octBasis 1) (octMul (octBasis 2) (octBasis 3)) |
| `ShannonC7.SheafAndSFTBarriers` | `ShannonC7.octonion_I3_in_O2_exact` | theorem | ∀ i j : Fin 3, octGram i j = if i = j then octBasis 0 2 else octZero |
| `ShannonC7.SheafAndSFTBarriers` | `ShannonC7.indepWeight_bddAbove` | theorem | [Fintype α] (sep) {w} (hw : ∀ a, 0 ≤ w a) → BddAbove {x \| ∃ S, IsSepClique sep S ∧ x = ∑ a ∈ S, w a} |
| `ShannonC7.SheafAndSFTBarriers` | `ShannonC7.indepWeight_nonneg` | theorem | [Fintype α] {sep} {w} (hw : ∀ a, 0 ≤ w a) → 0 ≤ indepWeight sep w |
| `ShannonC7.SheafAndSFTBarriers` | `ShannonC7.sum_le_indepWeight` | theorem | [Fintype α] {sep} {w} (hw : ∀ a, 0 ≤ w a) {S : Finset α} (hS : IsSepClique sep S) → ∑ a ∈ S, w a ≤ indepWeight sep w |
| `ShannonC7.SheafAndSFTBarriers` | `ShannonC7.sft_two_state_perron_le_indepWeight` | theorem | sep irreflexive & symmetric → sft : TwoStateDelayedSFT α sep → hw : ∀ a, 0 ≤ w a → v : Fin 2 → ℝ, v ≥ 0, some v i > 0 → (∀ i, lam * v i ≤ (weightMatrix w).mulVec v i) → lam ≤ indepWeight sep w |
| `ShannonC7.SheafAndSFTBarriers` | `ShannonC7.sft_two_state_min_row_sum_le_indepWeight` | theorem | sep irreflexive & symmetric → sft → w ≥ 0 → min (M 0 0 + M 0 1) (M 1 0 + M 1 1) ≤ indepWeight sep w |
| `ShannonC7.SheafAndSFTBarriers` | `ShannonC7.sft_two_state_charpoly_abs_le_indepWeight` | theorem | sep irreflexive & symmetric → sft → w ≥ 0 → (lam^2 - (M00+M11)*lam + (M00*M11 - M01*M10) = 0) → \|lam\| ≤ indepWeight sep w |
| `ShannonC7.SlicePotentialBarrier` | `ShannonC7.cycleGraph_strongProd_indepNum_le_of_slicePotential` | theorem | [NeZero n] (hn : 2 ≤ n) {G} (V : Fin n → Finset α → ℝ) (μ : ℝ), (∀ t S S', SliceCompat G S S' → S.card + V (t+1) S' - V t S ≤ μ) → ((cycleGraph n ⊠ G).indepNum : ℝ) ≤ n * μ |
| `ShannonC7.SlicePotentialBarrier` | `ShannonC7.c7_strongProd_indepNum_le_of_slicePotential` | theorem | {G} (V : ZMod 7 → Finset α → ℝ) (μ : ℝ), (∀ t S S', SliceCompat G S S' → S.card + V (t+1) S' - V t S ≤ μ) → ((C7 ⊠ G).indepNum : ℝ) ≤ 7 * μ |
| `ShannonC7.SlicePotentialBarrier` | `ShannonC7.sliceCompat_iff_union_finset, sliceCompat_symm, sliceCompat_empty_right, sliceCompat_empty_left` | theorem | Basic SliceCompat algebra: union-finset equivalence, symmetry, and compatibility with the empty set for independent S. |
| `ShannonC7.SlicePotentialBarrier` | `ShannonC7.SliceCompat.left_isIndepSet, right_isIndepSet, card_add_le_indepNum` | theorem | SliceCompat G S S' → G.IsIndepSet S; → G.IsIndepSet S'; → S.card + S'.card ≤ G.indepNum |
| `ShannonC7.SlicePotentialBarrier` | `ShannonC7.sliceCompat_of_cycleGraph_strongProd_isIndepSet` | theorem | An independent set of cycleGraph n ⊠ G induces SliceCompat pairs on consecutive slices. |
| `ShannonC7.SlicePotentialBarrier` | `ShannonC7.sliceCompat_iff_cycleGraph_twoSlice_isIndepSet` | theorem | SliceCompat G S S' ↔ the two-slice set {i}×S ∪ {i+1}×S' is independent in cycleGraph n ⊠ G (n ≥ 2). |
| `ShannonC7.SlicePotentialBarrier` | `ShannonC7.sliceCompat_iff_c7_twoSlice_isIndepSet` | theorem | C7 version of the two-slice independence bridge. |
| `ShannonC7.SlicePotentialBarrier` | `ShannonC7.slicePotential_barrier_two_mul` | theorem | [Fintype α] (G : SimpleGraph α) {p} [NeZero p] (V : Fin p → Finset α → ℝ) (μ : ℝ), (∀ t S S', SliceCompat G S S' → S.card + V(t+1) S' - V t S ≤ μ) → (G.indepNum : ℝ) ≤ 2 * μ |
| `ShannonC7.SlicePotentialBarrier` | `ShannonC7.slicePotential_barrier` | theorem | Same hypotheses → ((p : ℝ)/2) * G.indepNum ≤ p * μ |
| `ShannonC7.SlicePotentialBarrier` | `ShannonC7.slicePotential_barrier_subtype` | theorem | Subtype/arbitrary-index-set variant of slicePotential_barrier. |
| `ShannonC7.SlicePotentialBarrier` | `ShannonC7.c7_slicePotential_barrier` | theorem | [Fintype α] (G) (V : Fin 7 → Finset α → ℝ) (μ) → (∀ t S S', SliceCompat G S S' → S.card + V(t+1) S' - V t S ≤ μ) → (7/2 : ℝ) * G.indepNum ≤ 7 * μ |
| `ShannonC7.SlicePotentialBarrier` | `ShannonC7.c7ZMod_slicePotential_barrier` | theorem | ZMod 7 version of c7_slicePotential_barrier. |
| `ShannonC7.SlicePotentialBarrier` | `ShannonC7.halfCardPotential_le` | theorem | [Fintype α] (G) {p} [NeZero p] (t : Fin p) (S S') (h : SliceCompat G S S') → (S.card : ℝ) + halfCardPotential p (t+1) S' - halfCardPotential p t S ≤ G.indepNum / 2 |
| `ShannonC7.SlicePotentialBarrier` | `ShannonC7.cycleGraph7_indepNum_eq_three` | theorem | (SimpleGraph.cycleGraph 7).indepNum = 3 |
| `ShannonC7.SlicePotentialBarrier` | `ShannonC7.c7_slicePotential_barrier_d1` | theorem | (V : Fin 7 → Finset (Fin 7) → ℝ), (∀ t S S', SliceCompat (cycleGraph 7) S S' → S.card + V(t+1) S' - V t S ≤ μ) → (21/2 : ℝ) ≤ 7 * μ |
| `ShannonC7.SlicePotentialBarrier` | `ShannonC7.c7_slicePotential_barrier_pow1` | theorem | Same for G = strongPowPi (cycleGraph 7) 1 on (Fin 1 → Fin 7) → (21/2 : ℝ) ≤ 7 * μ |
| `ShannonC7.SlicePotentialBarrier` | `ShannonC7.c7_slicePotential_barrier_pow2` | theorem | Same for G = strongPowPi (cycleGraph 7) 2 on (Fin 2 → Fin 7) → (35 : ℝ) ≤ 7 * μ |
| `ShannonC7.SlicePotentialBarrier` | `ShannonC7.c7_slicePotential_barrier_pow3` | theorem | Same for G = strongPowPi (cycleGraph 7) 3 on (Fin 3 → Fin 7) → (231/2 : ℝ) ≤ 7 * μ |
| `ShannonC7.UniversalSOSAndTensorBarriers` | `ShannonC7.submult_bound_c7_pow2_sq_ge_108` | theorem | (∀ k ≥ 1, α(C7^⊠k) ≤ F k) → (∀ a b ≥ 1, F(a+b) ≤ F a * F b) → (108 : ℝ) ≤ F 2 ^ 2 |
| `ShannonC7.UniversalSOSAndTensorBarriers` | `ShannonC7.submult_bound_c7_pow2_gt_tier1` | theorem | F upper-bounds α(C7^⊠k), submultiplicative, F k ≥ 0 for k ≥ 1 ⇒ (21 : ℝ)/2 < F 2 |
| `ShannonC7.UniversalSOSAndTensorBarriers` | `ShannonC7.submult_bound_c7_pow_ge_shannonCapacity_pow` | theorem | F upper-bounds α(C7^⊠k), submultiplicative, nonnegative ⇒ shannonCapacity (cycleGraph 7)^d ≤ F d for all d ≥ 1 |
| `ShannonC7.UniversalSOSAndTensorBarriers` | `ShannonC7.submult_bound_c7_pow_ge_w2b_pow` | theorem | Same hypotheses ⇒ (c7_lower_num_w2b / c7_lower_den_w2b)^d ≤ F d for all d ≥ 1 |
| `ShannonC7.UniversalSOSAndTensorBarriers` | `ShannonC7.boxFinset_isClique` | theorem | ∀ u : Fin k → ZMod 7, (strongPowPi C7 k).IsClique (boxFinset u : Set _) |
| `ShannonC7.UniversalSOSAndTensorBarriers` | `ShannonC7.IsTier1aFeasible.ofIndepSet` | theorem | I nonempty independent in C7^⊠k → (the autocorrelation matrix of I) is Tier1a-feasible and tier1aObj k M = \|I\| |
| `ShannonC7.UniversalSOSAndTensorBarriers` | `ShannonC7.IsTier1aFeasible.kronecker` | theorem | IsTier1aFeasible a M → IsTier1aFeasible b N → IsTier1aFeasible (a+b) (kronC7 M N) ∧ tier1aObj (a+b) (kronC7 M N) = tier1aObj a M * tier1aObj b N |
| `ShannonC7.UniversalSOSAndTensorBarriers` | `ShannonC7.cos_pi_div_seven_bounds` | theorem | (90096 : ℝ)/100000 < Real.cos (Real.pi/7) ∧ Real.cos (Real.pi/7) < (90097 : ℝ)/100000 |
| `ShannonC7.UniversalSOSAndTensorBarriers` | `ShannonC7.lovaszThetaC7_pow_four_eq` | theorem | lovaszThetaC7 ^ 4 = qcZEval ⟨2793, -15680, 14112⟩ (Real.cos (Real.pi / 7)) |
| `ShannonC7.UniversalSOSAndTensorBarriers` | `ShannonC7.M4_isTier1aFeasible` | theorem | IsTier1aFeasible 4 M4 := by ... |
| `ShannonC7.UniversalSOSAndTensorBarriers` | `ShannonC7.M4_tier1aObj_eq` | theorem | tier1aObj 4 M4 = lovaszThetaC7 ^ 4 |
| `ShannonC7.UniversalSOSAndTensorBarriers` | `ShannonC7.tier1a_c7_pow4_exact_collapse` | theorem | ∃ M : Matrix (Fin 4 → ZMod 7) (Fin 4 → ZMod 7) ℝ, IsTier1aFeasible 4 M ∧ tier1aObj 4 M = lovaszThetaC7 ^ 4 |
| `ShannonC7.UniversalSOSAndTensorBarriers` | `ShannonC7.tier1a_c7_pow_4q_exact_collapse` | theorem | ∀ q : ℕ, 1 ≤ q → ∃ M, IsTier1aFeasible (4*q) M ∧ tier1aObj (4*q) M = lovaszThetaC7 ^ (4*q) |
| `ShannonC7.UniversalSOSAndTensorBarriers` | `ShannonC7.no_low_degree_clique_tensor` | theorem | [Field F] [CharZero F] {G} {m} (hm : 3 ≤ m) {u w} (hne : u ≠ w) (hnadj : ¬ G.Adj u w) {T : (Fin m → V) → F}, IsCliqueTensor G m T → ¬ HasBoolPolyDegreeLe m (m - 2) T |
| `ShannonC7.UniversalSOSAndTensorBarriers` | `ShannonC7.cwTensor_hasSliceRankLe_three` | theorem | [CommRing F] (q : ℕ) → HasSliceRankLe 3 (cwTensor F q) 3 |
| `ShannonC7.UniversalSOSAndTensorBarriers` | `ShannonC7.HasSliceRankLe.multilinearRestrict` | theorem | [Fintype W] [CommSemiring F] {m k} {T : (Fin m → V) → F} {R : (Fin m → W) → F}, HasSliceRankLe m R k → IsMultilinearRestriction m T R → HasSliceRankLe m T k |
| `ShannonC7.UniversalSOSAndTensorBarriers` | `ShannonC7.c7_no_cwTensor_restriction` | theorem | [Field F] (q : ℕ) {T : (Fin 3 → Fin 7) → F}, IsCliqueTensor (cycleGraph 7) 3 T → ¬ IsMultilinearRestriction 3 T (cwTensor F q) |
| `ShannonC7.UniversalSOSAndTensorBarriers` | `ShannonC7.c7_pow2_no_cwTensor_restriction` | theorem | [Field F] (q : ℕ) {T : (Fin 3 → Fin 2 → Fin 7) → F}, IsCliqueTensor (strongPowPi (cycleGraph 7) 2) 3 T → ¬ IsMultilinearRestriction 3 T (cwTensor F q) |
| `ShannonC7.UniversalSOSAndTensorBarriers` | `ShannonC7.c7_pow3_no_cwTensor_restriction` | theorem | [Field F] (q : ℕ) {T : (Fin 3 → Fin 3 → Fin 7) → F}, IsCliqueTensor (strongPowPi (cycleGraph 7) 3) 3 T → ¬ IsMultilinearRestriction 3 T (cwTensor F q) |
| `ShannonC7.MinrankLower` | `ShannonC7.IsFittingMatrix.comap_iso` | theorem | (e : G ≃g H) → IsFittingMatrix H M → IsFittingMatrix G (M.submatrix e.toEquiv e.toEquiv) |
| `ShannonC7.MinrankLower` | `ShannonC7.rank_ge_of_iso` | theorem | (e : G ≃g H) → IsFittingMatrix H M → (∀ N, IsFittingMatrix G N → k ≤ N.rank) → k ≤ M.rank |
| `ShannonC7.MinrankLower` | `ShannonC7.c7NonAdjCoord_sound, c7Pow2NonAdjNat_sound, c7Pow3NonAdjNat_sound` | theorem | c7NonAdjCoord a b = true → a ≠ b ∧ ¬ (cycleGraph 7).Adj a b (and analogous statements for pullGraph fin49EquivProd7 (C7 ⊠ C7) and pullGraph fin343EquivPi3 (strongPowPi C7 3)) |
| `ShannonC7.MinrankLower` | `ShannonC7.exists_normalized_factorization_of_fitting` | theorem | {N m r} (hmr : m ≤ r) [Field F] {G : SimpleGraph (Fin N)} {M}, IsFittingMatrix G M → M.rank ≤ r → I : Fin m → Fin N injective and pairwise non-adjacent → ∃ U V : Fin N → Fin r → F, (∀ x, ∑ c, U x c * V x c ≠ 0) ∧ (∀ x y, x ≠ y → ¬ G.Adj x y → ∑ c, U x c * V y c = 0) ∧ (∀ w a, w ≠ I a → ¬ G.Adj w … |
| `ShannonC7.MinrankLower` | `ShannonC7.allLt_iff` | theorem | allLt n p = true ↔ ∀ i : ℕ, i < n → p i = true |
| `ShannonC7.MinrankLower` | `ShannonC7.hasBit_eq_testBit` | theorem | hasBit x c = x.testBit c |
| `ShannonC7.MinrankLower` | `ShannonC7.testBit_candMask` | theorem | testBit (candMask allMask uZ vZ) c = ... characterising the candidate mask by the uZ/vZ masks |
| `ShannonC7.MinrankLower` | `ShannonC7.sac_refutation_sound` | theorem | {N m r n_rem} (hmr : m ≤ r) (hnrem : n_rem ≤ 512) [Field F] {G : SimpleGraph (Fin N)} {M : Matrix (Fin N) (Fin N) F}, IsFittingMatrix G M → M.rank ≤ r → (I : Fin m → Fin N) injective and independent → (rem : Fin n_rem → Fin N) → nonadj/nonadjI Bool tests verifiably sound → checkInit n_rem m initM… |
| `ShannonC7.MinrankLower` | `ShannonC7.k2_I_bounds, k2_rem_bounds, k2_I_indep, k2_checkInit_ok, k2_verifyTrace_ok` | theorem (private) | Kernel decide/boolean checks on the k2 certificate: allLt 10 (get512 k2ITree a < 49), allLt ... k2RemTree ..., pairwise independence of k2 I, checkInit ok, verifyTrace ok |
| `ShannonC7.MinrankLower` | `ShannonC7.haemers_minrank_c7_sq_ge_twelve` | theorem | [Field F] (M : Matrix (Fin 7 × Fin 7) (Fin 7 × Fin 7) F), IsFittingMatrix (C7 ⊠ C7) M → 12 ≤ M.rank |
| `ShannonC7.MinrankLower` | `ShannonC7.haemers_minrank_c7_pow2_ge_twelve` | theorem | [Field F] (M : Matrix (Fin 2 → Fin 7) (Fin 2 → Fin 7) F), IsFittingMatrix (strongPowPi C7 2) M → 12 ≤ M.rank |
| `ShannonC7.MinrankLower` | `ShannonC7.haemers_minrank_c7_strongPow2_ge_twelve` | theorem | [Field F] (M : Matrix (StrongPowV (Fin 7) 2) ... F), IsFittingMatrix (strongPow C7 2) M → 12 ≤ M.rank |
| `ShannonC7.MinrankLower` | `ShannonC7.haemers_minrank_c7_zmod_sq_ge_twelve` | theorem | [Field F] (M : Matrix (ZMod 7 × ZMod 7) ... F), IsFittingMatrix (C7 ⊠ C7) M → 12 ≤ M.rank |
| `ShannonC7.MinrankLower` | `ShannonC7.haemers_minrank_c7_zmod_strongPow2_ge_twelve` | theorem | [Field F] (M : Matrix (StrongPowV (ZMod 7) 2) ... F), IsFittingMatrix (strongPow C7 2) M → 12 ≤ M.rank |
| `ShannonC7.MinrankLower` | `ShannonC7.haemers_c7_pow2_exceeds_lovasz` | theorem | [Field F] (M : Matrix (Fin 2 → Fin 7) (Fin 2 → Fin 7) F), IsFittingMatrix (strongPowPi C7 2) M → lovaszThetaC7 ^ 2 < (M.rank : ℝ) |
| `ShannonC7.MinrankLower` | `ShannonC7.haemers_minrank_c7_pow3_ge_thirtyfive` | theorem | [Field F] (M : Matrix (Fin 3 → Fin 7) (Fin 3 → Fin 7) F), IsFittingMatrix (strongPowPi C7 3) M → 35 ≤ M.rank |
| `ShannonC7.MinrankLower` | `ShannonC7.haemers_minrank_c7_strongPow3_ge_thirtyfive` | theorem | [Field F] (M : Matrix (StrongPowV (Fin 7) 3) ... F), IsFittingMatrix (strongPow C7 3) M → 35 ≤ M.rank |
| `ShannonC7.MinrankLower` | `ShannonC7.haemers_minrank_c7_zmod_strongPow3_ge_thirtyfive` | theorem | [Field F] (M : Matrix (StrongPowV (ZMod 7) 3) ... F), IsFittingMatrix (strongPow C7 3) M → 35 ≤ M.rank |
| `ShannonC7.MinrankLower` | `ShannonC7.k2_fin49_rank_ge_twelve, ShannonC7.k3_fin343_rank_ge_thirtyfive` | theorem (private) | Fin 49 / Fin 343 formulations of the rank ≥ 12 / rank ≥ 35 lower bounds (after contradiction from M.rank ≤ 11 / ≤ 34, using the soundness theorem and the kernel-checked traces). |
| `ShannonC7.TrieVerifier` | `ShannonC7.Trie7.memBool_eq_true_iff` | theorem | t.memBool x = true ↔ t.mem x |
| `ShannonC7.TrieVerifier` | `ShannonC7.Trie7.toFinset_card` | theorem | t.toFinset.card = t.card |
| `ShannonC7.TrieVerifier` | `ShannonC7.Trie7.disjoint_sound` | theorem | disjoint t₁ t₂ = true → ∀ x ∈ t₁, ∀ y ∈ t₂, ¬(x = y ∨ (strongPow C7 d).Adj x y) |
| `ShannonC7.TrieVerifier` | `ShannonC7.Trie7.to_indepSet_of_isIndep` | theorem | t.isIndep = true → (strongPow C7 d).IsIndepSet (t.toFinset : Set _) |
| `ShannonC7.TrieVerifier` | `ShannonC7.Trie7.card_le_indepNum` | theorem | t.isIndep = true → t.card ≤ (strongPow C7 d).indepNum |
| `ShannonC7.TrieVerifier` | `ShannonC7.Trie7.card_le_cycleGraph7_indepNum` | theorem | t.isIndep = true → t.card ≤ (strongPowPi (SimpleGraph.cycleGraph 7) d).indepNum |
| `ShannonC7.TrieVerifier` | `ShannonC7.Trie7.toFinset_subset_of_isSubset` | theorem | isSubset t₁ t₂ = true → t₁.toFinset ⊆ t₂.toFinset |
| `ShannonC7.TrieVerifier` | `ShannonC7.Trie7.closedNbrCount_eq` | theorem | closedNbrCount t w = (t.toFinset.filter (fun x => closeBool x w)).card |
| `ShannonC7.TrieVerifier` | `ShannonC7.Trie7.closedNbr_inter_eq_singleton` | theorem | closedNbrCount t w = 1 → t.memBool s = true → (s = w ∨ Adj s w) → ∀ x ∈ t.toFinset, (x = w ∨ Adj x w) ↔ x = s |
| `ShannonC7.TrieVerifier` | `ShannonC7.Trie7.allWords_sound` | theorem | t.allWords p = true → ∀ x ∈ t.toFinset, p x = true |
| `ShannonC7.TrieVerifier` | `ShannonC7.Trie7.countIf_eq` | theorem | t.countIf p = (t.toFinset.filter (fun x => p x = true)).card |
| `ShannonC7.TrieVerifier` | `ShannonC7.Trie7.disjointCommonNbr_sound` | theorem | disjointCommonNbr p0 p1 x = true → ∀ w ∈ x.toFinset, ¬(p0.inClosedNbr w = true ∧ p1.inClosedNbr w = true) |
| `ShannonC7.TrieVerifier` | `ShannonC7.Trie7.countOutside_eq` | theorem | countOutside p0 p1 x = (x.toFinset.filter (fun w => ¬ p0.inClosedNbr w = true ∧ ¬ p1.inClosedNbr w = true)).card |
| `ShannonC7.ValidTuple` | `ShannonC7.ValidTuple.star_profile` | theorem | (τ₁.star τ₂).profile = τ₁.profile.star τ₂.profile |
| `ShannonC7.ValidTuple` | `ShannonC7.ValidTuple.card_le_indepNum` | theorem | τ.profile.a ≤ G.indepNum |
| `ShannonC7.ValidTuple` | `ShannonC7.ValidTuple.le_shannonCapacity` | theorem | 0 < m → τ : ValidTuple (strongPow G m) → (τ.profile.a : ℝ)^(1/m) ≤ shannonCapacity G |
| `ShannonC7.ValidTuple` | `ShannonC7.ValidTuple.evalTree_profile` | theorem | (τ.evalTree t).profile = t.evalProfile τ.profile |
| `ShannonC7.ValidTuple` | `ShannonC7.ValidTuple.le_shannonCapacity_cycleGraph7_of_evalTree` | theorem | 0 < m → 0 < den → τ : ValidTuple (strongPow C7 m) → t : SplitTree k → num^(m*k) ≤ den^(m*k) * (t.evalProfile τ.profile).a → num/den ≤ shannonCapacity (SimpleGraph.cycleGraph 7) |
| `ShannonC7.ValidTuple` | `ShannonC7.ValidTuple.ofTrie7_profile_eq` | theorem | (ValidTuple.ofTrie7 ...).profile has a=tI.card, b=ports.length, c=tX.card, d=tX.countOutside tP0 tP1 |
| `ShannonC7.ValidTuple` | `ShannonC7.alpha_c7_pow10_ge_134753` | theorem | 134753 ≤ (strongPowPi (SimpleGraph.cycleGraph 7) 10).indepNum |
| `ShannonC7.ValidTuple` | `ShannonC7.c7_lower_itty` | theorem | 3258020737293 / 1000000000000 ≤ shannonCapacity (SimpleGraph.cycleGraph 7) |
| `ShannonC7.ValidTuple` | `ShannonC7.c7_lower_bpz_v1` | theorem | 3258805369885 / 1000000000000 ≤ shannonCapacity (SimpleGraph.cycleGraph 7) |
| `ShannonC7.ValidTuple` | `ShannonC7.c7_lower_gao` | theorem | 3258789153908 / 1000000000000 ≤ shannonCapacity (SimpleGraph.cycleGraph 7) |
| `ShannonC7.ValidTuple` | `ShannonC7.c7_lower_bpz_v1_15` | theorem | 3258805369885465 / 1000000000000000 ≤ shannonCapacity (SimpleGraph.cycleGraph 7) |
| `ShannonC7.HeteroLayered` | `ShannonC7.AsymProfile.prodAligned_eq` | theorem | Componentwise formulas for prodAligned: a=(p.a-p.b)(q.a-q.b)+p.b q.c+p.c q.b; b=p.b q.d+p.d q.b; c=p.c q.c; d=p.d q.d+(p.h+p.v)(q.h+q.v); h=p.h q.d+p.d q.h; v=p.v q.d+p.d q.v |
| `ShannonC7.HeteroLayered` | `ShannonC7.HeteroGadget.prod_asymProfile` | theorem | (g₁.prod g₂).asymProfile = g₁.asymProfile.prod g₂.asymProfile |
| `ShannonC7.HeteroLayered` | `ShannonC7.HeteroGadget.terminal_card_le_indepNum` | theorem | (core₁.I.card-core₁.S.card)*(core₂.I.card-core₂.S.card) + core₁.S.card*aux₂.X.card + aux₁.X.card*core₂.S.card ≤ (G ⊠ H).indepNum |
| `ShannonC7.HeteroLayered` | `ShannonC7.HeteroGadget.oneSidedTerminal_card_le_indepNum` | theorem | One-sided terminal variant with arbitrary independent X₁ avoiding N[P1] and X₂ independent in H gives the same product bound. |
| `ShannonC7.HeteroLayered` | `ShannonC7.HeteroGadget.evalGadget_asymProfile` | theorem | (evalGadget bases t).asymProfile = evalProfile (fun i => (bases i).asymProfile) t |
| `ShannonC7.HeteroLayered` | `ShannonC7.HeteroDAG.eval_le_indepNum` | theorem | Realizable G (bases i) → eval bases ops = some (d, prof) → prof.a ≤ (strongPow G d).indepNum |
| `ShannonC7.HeteroLayered` | `ShannonC7.HeteroDAG.eval_terminal_le_indepNum` | theorem | Two evaluated DAG results (d₁,p₁),(d₂,p₂) satisfy p₁.terminalSize p₂ ≤ (strongPow G (d₁+d₂)).indepNum |
| `ShannonC7.HeteroLayered` | `ShannonC7.PortSystem.prod_profile` | theorem | Derangement φ : ι ≃ ι → (prod φ hφ ps1 ps2).profile = ps1.profile.star ps2.profile |
| `ShannonC7.HeteroLayered` | `ShannonC7.LayeredTuple.upgradeProd_asymProfile` | theorem | (L1.upgradeProd L2).asymProfile = L1.layeredProfile.upgradeProd L2.layeredProfile |
| `ShannonC7.HeteroLayered` | `ShannonC7.LayeredTuple.prod_profile_bounds` | theorem | Layered product bounds: outer profile upgrades; bX = bX1*pY2 + pY1*bX2; e1*e2 - hY1*hY2 - vY1*vY2 ≤ e; dY1*dY2 ≤ dY; ... |
| `ShannonC7.HeteroLayered` | `ShannonC7.baseHetero5D_asymProfile` | theorem | baseHetero5D.asymProfile = ⟨367, 8, 367, 322, 19, 26⟩ |
| `ShannonC7.LayeredSubstLower` | `ShannonC7.card_multiWordSet` | theorem | card (multiWordSet e R x) = ∏ i, (R i).w (x i) |
| `ShannonC7.LayeredSubstLower` | `ShannonC7.isIndepSet_multiWordSet` | theorem | multiWordSet e R x is independent in strongPowPi G (∑ e i) |
| `ShannonC7.LayeredSubstLower` | `ShannonC7.sep_multiWordSet` | theorem | sep a b = true → Sep (strongPowPi G (∑ e i)) (multiWordSet e R (x with a)) (multiWordSet e R (x with b)) |
| `ShannonC7.LayeredSubstLower` | `ShannonC7.card_multiSubstSet` | theorem | card (multiSubstSet e R S a) = ∑ x ∈ S.T a, ∏ i, (R i).w (x i) |
| `ShannonC7.LayeredSubstLower` | `ShannonC7.w_multiSubst` | theorem | (R.multiSubst S).w a = ∑ x ∈ S.T a, ∏ i, (R i).w (x i) |
| `ShannonC7.LayeredSubstLower` | `ShannonC7.le_indepNum_multiCode` | theorem | ∑ x ∈ K.C, ∏ i, (R i).w (x i) ≤ (strongPowPi G (∑ e i)).indepNum |
| `ShannonC7.LayeredSubstLower` | `ShannonC7.T2a_ok / T3b_ok / C4a_ok` | theorem | substListOK T2aList = true; substListOK T3bList = true; codeListOK C4aList = true |
| `ShannonC7.LayeredSubstLower` | `ShannonC7.w_hetGao` | theorem | Weight formulas for hetGao: B weight = B_L B_R + H_L D_R + V_L A_R + D_L V_R + A_L H_R; N weight = \|J0_N\| N_R + \|JH_out\| D_R + \|JV_out\| A_R; etc. |
| `ShannonC7.LayeredSubstLower` | `ShannonC7.hetGao_P_O_eq` | theorem | (hetGao R_L R_R inp₁).P .O = ...inp₂ .P .O and same for H,V slices |
| `ShannonC7.ComplementLower` | `ShannonC7.alpha_c7_compl_pow5_ge_35` | theorem | 35 ≤ (strongPowPi (SimpleGraph.cycleGraph 7)ᶜ 5).indepNum |
| `ShannonC7.ComplementLower` | `ShannonC7.c7_compl_lower_35` | theorem | (35 : ℝ)^(1/5 : ℝ) ≤ shannonCapacity (SimpleGraph.cycleGraph 7)ᶜ |
| `ShannonC7.ComplementLower` | `ShannonC7.complFrontierCard_eq` | theorem | complProf7.a = complFrontierCard |
| `ShannonC7.ComplementLower` | `ShannonC7.complFrontierCard_le_indepNum` | theorem | complFrontierCard ≤ (strongPowPi (SimpleGraph.cycleGraph 7)ᶜ 140).indepNum |
| `ShannonC7.ComplementLower` | `ShannonC7.compl_frontier_pow_le` | theorem | c7_compl_lower_num^140 ≤ c7_compl_lower_den^140 * complFrontierCard |
| `ShannonC7.ComplementLower` | `ShannonC7.c7_compl_lower_frontier` | theorem | (2036699207167477 : ℝ)/(10^15 : ℝ) ≤ shannonCapacity (SimpleGraph.cycleGraph 7)ᶜ |
| `ShannonC7.ComplementLower` | `ShannonC7.c7_compl_lower_gt_bh` | theorem | (17 : ℝ)^(1/4 : ℝ) < shannonCapacity (SimpleGraph.cycleGraph 7)ᶜ |
| `ShannonC7.ComplementLower` | `ShannonC7.c7_compl_lower_gt_35` | theorem | (35 : ℝ)^(1/5 : ℝ) < shannonCapacity (SimpleGraph.cycleGraph 7)ᶜ |
| `ShannonC7.ContinuousTorusAndCatalytic` | `ShannonC7.circ7m_adj` | theorem | (circ7m m).Adj u v ↔ u ≠ v ∧ finCyclicDist u v ≤ 2*m - 1 |
| `ShannonC7.ContinuousTorusAndCatalytic` | `ShannonC7.circ7m_pow_indepNum_eq` | theorem | 0 < m → (strongPowPi (circ7m m) d).indepNum = (strongPowPi (SimpleGraph.cycleGraph 7) d).indepNum |
| `ShannonC7.ContinuousTorusAndCatalytic` | `ShannonC7.circ7m_shannonCapacity_eq` | theorem | 0 < m → shannonCapacity (circ7m m) = shannonCapacity (SimpleGraph.cycleGraph 7) |
| `ShannonC7.ContinuousTorusAndCatalytic` | `ShannonC7.circ7m_lovasz_upper` | theorem | 0 < m → shannonCapacity (circ7m m) ≤ lovaszThetaC7 |
| `ShannonC7.ContinuousTorusAndCatalytic` | `ShannonC7.continuous_torus7_packing_le_indepNum` | theorem | Torus7Packing S → S.card ≤ (strongPowPi (SimpleGraph.cycleGraph 7) d).indepNum |
| `ShannonC7.ContinuousTorusAndCatalytic` | `ShannonC7.continuous_torus7_exact_equivalence` | theorem | (∃ S, Torus7Packing S ∧ S.card = indepNum) ∧ (∀ S, Torus7Packing S → S.card ≤ indepNum) |
| `ShannonC7.ContinuousTorusAndCatalytic` | `ShannonC7.c7_prod_compl_shannonCapacity_eq_seven` | theorem | shannonCapacity (SimpleGraph.cycleGraph 7 ⊠ (SimpleGraph.cycleGraph 7)ᶜ) = 7 |
| `ShannonC7.ContinuousTorusAndCatalytic` | `ShannonC7.alpha_c7_prod_compl_sq_eq_fourteen` | theorem | (cycleGraph 7 ⊠ (cycleGraph 7ᶜ ⊠ cycleGraph 7ᶜ)).indepNum = 14 |
| `ShannonC7.ContinuousTorusAndCatalytic` | `ShannonC7.alpha_c7_prod_c9_ge_thirteen` | theorem | 13 ≤ (SimpleGraph.cycleGraph 7 ⊠ SimpleGraph.cycleGraph 9).indepNum |
| `ShannonC7.ContinuousTorusAndCatalytic` | `ShannonC7.alpha_c7_pow3_prod_c5_ge_seventythree` | theorem | 73 ≤ ((strongPowPi (SimpleGraph.cycleGraph 7) 3) ⊠ SimpleGraph.cycleGraph 5).indepNum |
| `ShannonC7.LinearPrimeCayley` | `ShannonC7.subspace_vanishing_degree_bound` | theorem | [Fact p.Prime] W : Submodule (ZMod p) (Fin n → ZMod p) → P : MvPolynomial (Fin n) (ZMod p) → P(0) ≠ 0 → (∀ w ∈ W, w ≠ 0 → P(w)=0) → (p-1) * finrank W ≤ P.totalDegree |
| `ShannonC7.LinearPrimeCayley` | `ShannonC7.primeCayley_linearIndepNum_le` | theorem | [Fact p.Prime] → linearIndepNum (primeCayleyGraph p S) n ≤ p ^ (((cayleyNonEdges p S).card * n)/(p-1)) |
| `ShannonC7.LinearPrimeCayley` | `ShannonC7.primeCayley_linearShannonCapacity_le` | theorem | [Fact p.Prime] → linearShannonCapacity (primeCayleyGraph p S) ≤ p ^ ((cayleyNonEdges p S).card / (p-1)) |
| `ShannonC7.LinearPrimeCayley` | `ShannonC7.primeCycleCompl_linearIndepNum_eq` | theorem | [Fact p.Prime] (3 ≤ p) (n) → linearIndepNum (primeCycleComplGraph p) n = p ^ ((2*n)/(p-1)) |
| `ShannonC7.LinearPrimeCayley` | `ShannonC7.primeCycleCompl_linearShannonCapacity_eq` | theorem | [Fact p.Prime] (3 ≤ p) → linearShannonCapacity (primeCycleComplGraph p) = p ^ (2/(p-1)) |
| `ShannonC7.LinearPrimeCayley` | `ShannonC7.c7_compl_linearShannonCapacity_eq` | theorem | linearShannonCapacity C7ᶜ = (7 : ℝ)^((1:ℝ)/3) |
| `ShannonC7.LinearPrimeCayley` | `ShannonC7.c7_compl_linear_strict_gap` | theorem | linearShannonCapacity C7ᶜ = 7^(1/3) ∧ linearShannonCapacity C7ᶜ < shannonCapacity C7ᶜ |
| `ShannonC7.LinearPrimeCayley` | `ShannonC7.c5_linearShannonCapacity_eq_sqrt_five` | theorem | linearShannonCapacity (primeCayleyGraph 5 {1,4}) = Real.sqrt 5 |
| `ShannonC7.LinearPrimeCayley` | `ShannonC7.primeCayley_linear_lt_alpha` | theorem | 1 ≤ degBar → p^degBar < 2^(p-1) → linearShannonCapacity G < 2 ∧ 2 ≤ α(G) ∧ α(G) ≤ shannonCapacity G |
| `ShannonC7.LinearPrimeCayley` | `ShannonC7.primeCayley_linearShannonCapacity_mul_compl_le` | theorem | linearShannonCapacity (primeCayleyGraph p S) * linearShannonCapacity (primeCayleyGraph p S)ᶜ ≤ p |
| `ShannonC7.LinearPrimeCayley` | `ShannonC7.cor_g15b_c7_compl / cor_g15b_c11_compl / cor_g15b_G19_7` | theorem | Instantiations: Θ_lin(C7ᶜ)<2≤α(C7ᶜ)≤Θ(C7ᶜ); same for C11ᶜ; and circulant G19_7 with Θ_lin ≤ 19^(2/9) <2 |
| `ShannonC7.Stage20Records` | `ShannonC7.c7_compl_lower_s20` | theorem | (2056599295491104 : ℝ)/(1000000000000000 : ℝ) ≤ shannonCapacity (SimpleGraph.cycleGraph 7)ᶜ |
| `ShannonC7.Stage20Records` | `ShannonC7.c7_compl_lower_s20_gt_baseline` | theorem | (c7_compl_lower_num : ℝ)/(c7_compl_lower_den : ℝ) < (c7_compl_lower_num_s20 : ℝ)/(c7_compl_lower_den_s20 : ℝ) |
| `ShannonC7.Stage20Records` | `ShannonC7.c7c_slicing_ceilings` | theorem | α((C7ᶜ)^3) ≤ 8 → α((C7ᶜ)^4) ≤ 18 ∧ α(C5 ⊠ (C7ᶜ)^3) ≤ 20 |
| `ShannonC7.Stage20Records` | `ShannonC7.alpha_c7c_pow2_eq_4 / alpha_c5_c7c_eq_4 / alpha_c5_c7c_pow2_eq_9` | theorem | Exact values: α((C7ᶜ)^2)=4; α(C5 ⊠ C7ᶜ)=4; α(C5 ⊠ (C7ᶜ)^2)=9 |
| `ShannonC7.Stage20Records` | `ShannonC7.alpha_c7c_pow4_ge_17 / alpha_c7c_pow6_ge_73 / alpha_c7c_pow7_ge_152 / alpha_c7c_pow8_ge_320 / alpha_c7c_pow10_ge_1280` | theorem | 17 ≤ α((C7ᶜ)^4); 73 ≤ α((C7ᶜ)^6); 152 ≤ α((C7ᶜ)^7); 320 ≤ α((C7ᶜ)^8); 1280 ≤ α((C7ᶜ)^10) |
| `ShannonC7.Stage20Records` | `ShannonC7.alpha_c5_c7c_pow3_ge_19 / alpha_c5_c7c_pow4_ge_40 / alpha_c5_c7c_pow5_ge_80` | theorem | 19 ≤ α(C5 ⊠ (C7ᶜ)^3); 40 ≤ α(C5 ⊠ (C7ᶜ)^4); 80 ≤ α(C5 ⊠ (C7ᶜ)^5) |
| `ShannonC7.Stage20Records` | `ShannonC7.alpha_c5_prod_c7_eq_7` | theorem | α(C5 ⊠ C7) = 7 |
| `ShannonC7.Stage20Records` | `ShannonC7.alpha_c7_pow3_prod_c5_ge_74` | theorem | 74 ≤ α(C7^3 ⊠ C5) |
| `ShannonC7.Stage20Records` | `ShannonC7.alpha_c5_prod_c7_pow4_ge_236` | theorem | 236 ≤ α(C5 ⊠ C7^4) |
| `ShannonC7.Stage20Records` | `ShannonC7.alpha_c5_prod_c7_pow3_le_80_of_pow2_le_23` | theorem | α(C5 ⊠ C7^2) ≤ 23 → α(C5 ⊠ C7^3) ≤ 80 |
| `ShannonC7.Stage20Records` | `ShannonC7.c5_het_quad_lift / c5_quad_lift` | theorem | Quadratic lift inequalities from C5 × complement gadgets; c5_het_quad_lift is the heterogeneous version |
| `ShannonC7.Stage20Records` | `ShannonC7.s2a_quadratic_port_gain` | theorem | B+b=M → N+A+D=M → (B²+bD+bA+Db+Ab)+(bN+Nb) = M²+b² |
| `ShannonC7.Stage21Records` | `ShannonC7.Stage21Records.trans_family_compl_quad_lift` | theorem | Uniformly transitive automorphism family φ with constant k: \|U₁\|*\|U₂\| ≤ \|W\| * α(G₁ ⊠ G₂) for independent U₁ ⊆ H ⊠ G₁, U₂ ⊆ Hᶜ ⊠ G₂ |
| `ShannonC7.Stage21Records` | `ShannonC7.Stage21Records.vt_compl_quad_lift / vt_self_compl_het_quad_lift / vt_self_compl_quad_lift` | theorem | Vertex-transitive specializations: \|U₁\|\|U₂\| ≤ \|W\| α(G₁⊠G₂); self-complementary variant \|U\|² ≤ \|W\| α(G⊠G); heterogeneous self-complementary version |
| `ShannonC7.Stage21Records` | `ShannonC7.Stage21Records.fiber_compl_quad_lift / fiber_self_compl_quad_lift` | theorem | Fibre-wise quadratic lift: ∑_x \|U₁_x\| \|U₂_{σx}\| ≤ α(G₁⊠G₂); self-complementary ∑_x \|U_x\|\|V_{ψ⁻¹x}\| ≤ α(G₁⊠G₂) |
| `ShannonC7.Stage21Records` | `ShannonC7.Stage21Records.c7_compl_quad_lift` | theorem | U₁ ⊆ C7 ⊠ G₁, U₂ ⊆ C7ᶜ ⊠ G₂ independent → \|U₁\|\|U₂\| ≤ 7 α(G₁⊠G₂) |
| `ShannonC7.Stage21Records` | `ShannonC7.Stage21Records.paley_het_quad_lift / paley_quad_lift / paley5/13/17/29 lifts` | theorem | Paley(q) quadratic lift \|U₁\|\|U₂\| ≤ q α(G₁⊠G₂); certified for p=5,13,17,29 with explicit nonresidues |
| `ShannonC7.Stage21Records` | `ShannonC7.Stage21Records.indepNum_coNormalProd_eq / alpha_c7_coNormal_sq_eq_9` | theorem | α(G * H) = α(G)·α(H); α(C7 * C7) = 9 |
| `ShannonC7.Stage21Records` | `ShannonC7.Stage21Records.svc_clique_lower_bound / thmC_A3_sandwich_C7` | theorem | StrictVecColoring G k → clique size ≤ k+1; 7/Θ(C7) < 2148005/1000000 |
| `ShannonC7.Stage21Records` | `ShannonC7.Stage21Records.thmC_B1_single_type / thmC_B2_local_split / thmC_C_nonext32` | theorem | 3-tensor rank/slice decomposition theorems; thmC_C_nonext32 produces a maximal 32-vertex independent set in C7^3 |
| `ShannonC7.Stage21Records` | `ShannonC7.Stage21Records.no_z10_indep_mod10_c7_pow5 / no_z10_indep_367_368_369 / no_z5_indep_mod5_c7_pow5` | theorem | Symmetry constraints: Z10-invariant I ⊆ C7^5 has \|I\| % 10 ≤ 3 and \|I\| ∉ {367,368,369}; Z5-invariant has \|I\| % 5 ≤ 3 |
| `ShannonC7.Stage21Records` | `ShannonC7.Stage21Records.d3_1_product_extremal_obstruction / d2_1a_sip_tensor / lpDualMap_mul` | theorem | Delsarte product extremal obstruction, ℓ_p dual multiplicativity, and tensor product identity for lpDualMap |
| `ShannonC7.Stage21Records` | `ShannonC7.Stage21Records.c5_baseR5_het_lift` | theorem | For any 5-fibre independent U in C5⊠C7^d: 359\|U0\|+341\|U1\|+8\|U2\|+8\|U3\|+26\|U4\| ≤ α(C7^(d+5)) |
| `ShannonC7.Stage21Records` | `ShannonC7.Stage21Records.alpha_c7_pow8_ge_12143` | theorem | 12143 ≤ (strongPowPi (SimpleGraph.cycleGraph 7) 8).indepNum |
| `ShannonC7.Stage21Records` | `ShannonC7.Stage21Records.alpha_c7_pow9_ge_39676` | theorem | 39676 ≤ (strongPowPi (SimpleGraph.cycleGraph 7) 9).indepNum |
| `ShannonC7.Stage21Records` | `ShannonC7.Stage21Records.regular_clique_cover_strongProd_right/left / dual_clique_cover_pincer / cyclic_2slab_c7 / iterated_2slab_c7_pow3 / paley_pincer_below_1109` | theorem | Regular clique-cover bounds k α(G⊠H) ≤ \|ι\| α(G); dual pincer; 2·α(H⊠C7)≤7α(H); iterated cube bound; Paley pincer arithmetic below 1109 |
| `ShannonC7.Stage21C2Records` | `ShannonC7.Stage21C2Records.c5_disjoint_port_reduction` | theorem | Given C5FiberIndep U, moving S=U1∩U4 into fibres 0 and 2 yields a disjoint-port fibre family U' with exact cardinalities and \|U2\|+\|U3\|+\|S\| ≤ α(G) |
| `ShannonC7.Stage21C2Records` | `ShannonC7.Stage21C2Records.c5_disjoint_port_baseR5_invariant / c5_disjoint_port_s15_gain / c5_disjoint_port_quad_gain / c5_disjoint_port_quad_counterexample` | theorem | Weighted sums invariant for baseR5; s15 gain = +61312·s; quadratic fibre gain inequality; explicit Nat counterexample (0,5,10,10,5,5) |
| `ShannonC7.Stage21C2Records` | `ShannonC7.Stage21C2Records.no_z8_signed4_indep_mod8_c7_pow5 / no_z8_signed4_indep_367 / no_q8_z8_indep_mod8_c7_pow5` | theorem | If I ⊆ C7^5 independent is invariant under signed4C5 (or under any of the order-8 Q8/Z8 actions q8GenI/J, z8GenB21 for either flip), then \|I\| % 8 ≤ 3 and \|I\| ≠ 367 |
| `ShannonC7.Stage21C2Records` | `ShannonC7.Stage21C2Records.c5_c7_pow3_forced_33_and_d04_le_4 / c5_c7_pow3_exact_constraints` | theorem | Any C5-fibre independent U in C5⊠C7^3: weighted count ≤ 12239; if ≥12144 then \|U0\|+\|U1\|=33, 29≤\|U0\|+\|U4\|, 5≤33−\|U0\|≤28, and total ≥71 |
| `ShannonC7.Stage21C2Records` | `ShannonC7.Stage21C2Records.svc_one_factor_flat_submult` | theorem | Strict vector colourings of G (margin ε) and flat H (unit vectors, adjacent inner product −1/t) yield StrictVecColoring (G⊠H) (kH+kG+kG·kH) |
| `ShannonC7.Stage21C2Records` | `ShannonC7.Stage21C2Records.indepZero3_sr_le_3_of_alpha_le_2 / indepZero3_twoType_le_3_of_alpha_le_2` | theorem | For α(G)≤2 (and char≠2), explicit rank/slice decompositions of IsIndepZero3 tensors yield slice rank ≤3 |
| `ShannonC7.Stage21C2Records` | `ShannonC7.Stage21C2Records.minrk_ge_four_of_W_gt_two_alpha / minrk_ge_four_of_W_five_cycle` | theorem | Under connected complement, an edge, and either \|commonNbrUnion H u v\| > 2α(H) or a 5-cycle inside each commonNbrUnion, every fitting matrix of Hᶜ over any field has rank ≥4 |
| `ShannonC7.Stage21C2Records` | `ShannonC7.Stage21C2Records.orientedFitting_kronecker / tournamentZero_card_le_rank_sq / tournamentZero_universal_lower_bound / tournamentZero_char2_full_kill` | theorem | Oriented fitting matrices close under Kronecker; n ≤ rank(M)² for the tournament zero pattern; universal lower bound; char-2 full kill for r≥4 |
| `ShannonC7.Stage21C2Records` | `ShannonC7.Stage21C2Records.renyi_zero_clique_cover_bound / renyi_holder_pointwise / channel_fiber_isClique` | theorem | Clique-cover lower bound \|V\|/k ≤ t under Rényi zero-error cover weights; pointwise Hölder inequality; channel fibre clique property |
| `ShannonC7.Stage21C2Records` | `ShannonC7.Stage21C2Records.d2_2_1_gamma_identities / thmD2_2_zero_leak_primal_pstar` | theorem | Exact cosine/gamma constant identities and optimal zero-leak primal p* characterization for C7 |
| `ShannonC7.Stage21C2Records` | `ShannonC7.Stage21C2Records.c5_fiber_het_lift` | theorem | For C5FiberIndep U in G₁ and V in G₂: \|U0\|\|V0\|+\|U1\|\|V3\|+\|U2\|\|V1\|+\|U3\|\|V4\|+\|U4\|\|V2\| ≤ α(G₁⊠G₂) |
| `ShannonC7.Stage21C2Records` | `ShannonC7.Stage21C2Records.c5_s15SepP0_het_lift` | theorem | Any C5-fibre independent V in C5⊠C7^d: 46990439\|V0\|+41253285\|V1\|+2504616(\|V2\|+\|V3\|)+8180458\|V4\| ≤ α(C7^(15+d)) |
| `ShannonC7.Stage21C2Records` | `ShannonC7.Stage21C2Records.alpha_c7_pow9_ge_39684 / alpha_c7_pow18_ge_1643048719 / alpha_c7_pow19_ge_5359696580` | theorem | 39684 ≤ α(C7^9); 1643048719 ≤ α(C7^18); 5359696580 ≤ α(C7^19) |
| `ShannonC7.Stage21C2Records` | `ShannonC7.Stage21C2Records.cay41_compl_indepNum_le_two / cay41_compl_minrk_ge_four / conj_b23_refuted_cay41` | theorem | α(Cay41ᶜ) ≤ 2; every fitting matrix of Cay41ᶜ over any field has rank ≥4; Conjecture B2.3 and Lemma C-B2 refuted over all char≠2 and \|F\|≥5 (incl. F8) |
| `ShannonC7.Stage21C2Records` | `ShannonC7.Stage21C2Records.p7_multilinear_biclique_separation` | theorem | For n≥5, d≥1 and nonempty A,B with every a∈A adjacent to every b∈B in C_n^d, ∃ w : Finset (Fin d) → ℂ separating A (real part ≥1) from B (real part ≤−1) via multilinearCircleEmb |
| `ShannonC7.Main` | `ShannonC7.c7_shannonCapacity_tendsto` | theorem | theorem c7_shannonCapacity_tendsto : Filter.Tendsto (fun d : ℕ => ((strongPowPi (SimpleGraph.cycleGraph 7) d).indepNum : ℝ) ^ (1 / (d : ℝ))) Filter.atTop (nhds (shannonCapacity (SimpleGraph.cycleGraph 7))) |
| `ShannonC7.Main` | `ShannonC7.c7_shannonCapacity_sandwich` | theorem | theorem c7_shannonCapacity_sandwich : (c7_lower_num_w26 : ℝ) / (c7_lower_den_w26 : ℝ) ≤ shannonCapacity (SimpleGraph.cycleGraph 7) ∧ shannonCapacity (SimpleGraph.cycleGraph 7) ≤ lovaszThetaC7 |
| `ShannonC7.Main` | `ShannonC7.c7_lower_hierarchy` | theorem | theorem c7_lower_hierarchy : (c7_lower_num : ℝ) / (c7_lower_den : ℝ) < (c7_portfolio_num : ℝ) / (c7_portfolio_den : ℝ) ∧ (c7_portfolio_num : ℝ) / (c7_portfolio_den : ℝ) < (c7_lower_num_m1 : ℝ) / (c7_lower_den_m1 : ℝ) |
| `ShannonC7.Main` | `ShannonC7.c7_lower_hierarchy_extended` | theorem | theorem c7_lower_hierarchy_extended : (c7_lower_num : ℝ) / (c7_lower_den : ℝ) < (c7_portfolio_num : ℝ) / (c7_portfolio_den : ℝ) ∧ (c7_portfolio_num : ℝ) / (c7_portfolio_den : ℝ) < (c7_lower_num_m1 : ℝ) / (c7_lower_den_m1 : ℝ) ∧ (c7_lower_num_m1 : ℝ) / (c7_lower_den_m1 : ℝ) < (c7_lower_num_parity_… |
| `ShannonC7.Main` | `ShannonC7.c7_lower_hierarchy_w2b` | theorem | theorem c7_lower_hierarchy_w2b : (c7_lower_num : ℝ) / (c7_lower_den : ℝ) < (c7_portfolio_num : ℝ) / (c7_portfolio_den : ℝ) ∧ (c7_portfolio_num : ℝ) / (c7_portfolio_den : ℝ) < (c7_lower_num_m1 : ℝ) / (c7_lower_den_m1 : ℝ) ∧ (c7_lower_num_m1 : ℝ) / (c7_lower_den_m1 : ℝ) < (c7_lower_num_parity_peak … |
| `ShannonC7.Main` | `ShannonC7.c7_lower_hierarchy_s3b` | theorem | theorem c7_lower_hierarchy_s3b : (c7_lower_num : ℝ) / (c7_lower_den : ℝ) < (c7_portfolio_num : ℝ) / (c7_portfolio_den : ℝ) ∧ (c7_portfolio_num : ℝ) / (c7_portfolio_den : ℝ) < (c7_lower_num_m1 : ℝ) / (c7_lower_den_m1 : ℝ) ∧ (c7_lower_num_m1 : ℝ) / (c7_lower_den_m1 : ℝ) < (c7_lower_num_parity_peak … |
| `ShannonC7.Main` | `ShannonC7.c7_lower_hierarchy_w18` | theorem | theorem c7_lower_hierarchy_w18 : (c7_lower_num : ℝ) / (c7_lower_den : ℝ) < (c7_portfolio_num : ℝ) / (c7_portfolio_den : ℝ) ∧ (c7_portfolio_num : ℝ) / (c7_portfolio_den : ℝ) < (c7_lower_num_m1 : ℝ) / (c7_lower_den_m1 : ℝ) ∧ (c7_lower_num_m1 : ℝ) / (c7_lower_den_m1 : ℝ) < (c7_lower_num_parity_peak … |
| `ShannonC7.Main` | `ShannonC7.c7_lower_hierarchy_w20` | theorem | theorem c7_lower_hierarchy_w20 : (c7_lower_num : ℝ) / (c7_lower_den : ℝ) < (c7_portfolio_num : ℝ) / (c7_portfolio_den : ℝ) ∧ (c7_portfolio_num : ℝ) / (c7_portfolio_den : ℝ) < (c7_lower_num_m1 : ℝ) / (c7_lower_den_m1 : ℝ) ∧ (c7_lower_num_m1 : ℝ) / (c7_lower_den_m1 : ℝ) < (c7_lower_num_parity_peak … |
| `ShannonC7.Main` | `ShannonC7.c7_lower_hierarchy_w21` | theorem | theorem c7_lower_hierarchy_w21 : (c7_lower_num : ℝ) / (c7_lower_den : ℝ) < (c7_portfolio_num : ℝ) / (c7_portfolio_den : ℝ) ∧ (c7_portfolio_num : ℝ) / (c7_portfolio_den : ℝ) < (c7_lower_num_m1 : ℝ) / (c7_lower_den_m1 : ℝ) ∧ (c7_lower_num_m1 : ℝ) / (c7_lower_den_m1 : ℝ) < (c7_lower_num_parity_peak … |
| `ShannonC7.Main` | `ShannonC7.c7_lower_hierarchy_w22` | theorem | theorem c7_lower_hierarchy_w22 : (c7_lower_num : ℝ) / (c7_lower_den : ℝ) < (c7_portfolio_num : ℝ) / (c7_portfolio_den : ℝ) ∧ (c7_portfolio_num : ℝ) / (c7_portfolio_den : ℝ) < (c7_lower_num_m1 : ℝ) / (c7_lower_den_m1 : ℝ) ∧ (c7_lower_num_m1 : ℝ) / (c7_lower_den_m1 : ℝ) < (c7_lower_num_parity_peak … |
| `ShannonC7.Main` | `ShannonC7.c7_lower_hierarchy_w23` | theorem | theorem c7_lower_hierarchy_w23 : (c7_lower_num : ℝ) / (c7_lower_den : ℝ) < (c7_portfolio_num : ℝ) / (c7_portfolio_den : ℝ) ∧ (c7_portfolio_num : ℝ) / (c7_portfolio_den : ℝ) < (c7_lower_num_m1 : ℝ) / (c7_lower_den_m1 : ℝ) ∧ (c7_lower_num_m1 : ℝ) / (c7_lower_den_m1 : ℝ) < (c7_lower_num_parity_peak … |
| `ShannonC7.Main` | `ShannonC7.c7_lower_hierarchy_w24` | theorem | theorem c7_lower_hierarchy_w24 : (c7_lower_num : ℝ) / (c7_lower_den : ℝ) < (c7_portfolio_num : ℝ) / (c7_portfolio_den : ℝ) ∧ (c7_portfolio_num : ℝ) / (c7_portfolio_den : ℝ) < (c7_lower_num_m1 : ℝ) / (c7_lower_den_m1 : ℝ) ∧ (c7_lower_num_m1 : ℝ) / (c7_lower_den_m1 : ℝ) < (c7_lower_num_parity_peak … |
| `ShannonC7.Main` | `ShannonC7.c7_lower_hierarchy_w25` | theorem | theorem c7_lower_hierarchy_w25 : (c7_lower_num : ℝ) / (c7_lower_den : ℝ) < (c7_portfolio_num : ℝ) / (c7_portfolio_den : ℝ) ∧ (c7_portfolio_num : ℝ) / (c7_portfolio_den : ℝ) < (c7_lower_num_m1 : ℝ) / (c7_lower_den_m1 : ℝ) ∧ (c7_lower_num_m1 : ℝ) / (c7_lower_den_m1 : ℝ) < (c7_lower_num_parity_peak … |
| `ShannonC7.Main` | `ShannonC7.c7_lower_hierarchy_w26` | theorem | theorem c7_lower_hierarchy_w26 : (c7_lower_num : ℝ) / (c7_lower_den : ℝ) < (c7_portfolio_num : ℝ) / (c7_portfolio_den : ℝ) ∧ (c7_portfolio_num : ℝ) / (c7_portfolio_den : ℝ) < (c7_lower_num_m1 : ℝ) / (c7_lower_den_m1 : ℝ) ∧ (c7_lower_num_m1 : ℝ) / (c7_lower_den_m1 : ℝ) < (c7_lower_num_parity_peak … |
| `ShannonC7.Main` | `ShannonC7.c7_compl_sandwich` | theorem | theorem c7_compl_sandwich : (c7_compl_lower_num : ℝ) / (c7_compl_lower_den : ℝ) ≤ shannonCapacity (SimpleGraph.cycleGraph 7)ᶜ ∧ shannonCapacity (SimpleGraph.cycleGraph 7)ᶜ ≤ 1 + (Real.cos (Real.pi / 7))⁻¹ |
| `ShannonC7.Main` | `ShannonC7.c7_compl_sandwich_gt_bh` | theorem | theorem c7_compl_sandwich_gt_bh : (17 : ℝ) ^ (1 / 4 : ℝ) < shannonCapacity (SimpleGraph.cycleGraph 7)ᶜ ∧ shannonCapacity (SimpleGraph.cycleGraph 7)ᶜ ≤ 1 + (Real.cos (Real.pi / 7))⁻¹ |
| `ShannonC7.Main` | `ShannonC7.c7_pow4_sandwich` | theorem | theorem c7_pow4_sandwich : 108 ≤ (strongPowPi (SimpleGraph.cycleGraph 7) 4).indepNum ∧ (strongPowPi (SimpleGraph.cycleGraph 7) 4).indepNum ≤ 114 |
| `ShannonC7.Main` | `ShannonC7.c7_pow5_sandwich` | theorem | theorem c7_pow5_sandwich : 367 ≤ (strongPowPi (SimpleGraph.cycleGraph 7) 5).indepNum ∧ (strongPowPi (SimpleGraph.cycleGraph 7) 5).indepNum ≤ 399 |
| `ShannonC7.Main` | `ShannonC7.c7_pow6_lower` | theorem | theorem c7_pow6_lower : 1109 ≤ (strongPowPi (SimpleGraph.cycleGraph 7) 6).indepNum |
| `ShannonC7.Main` | `ShannonC7.c7_pow8_lower` | theorem | theorem c7_pow8_lower : 12119 ≤ (strongPowPi (SimpleGraph.cycleGraph 7) 8).indepNum |
| `ShannonC7.Main` | `ShannonC7.c7_pow9_lower` | theorem | theorem c7_pow9_lower : 39652 ≤ (strongPowPi (SimpleGraph.cycleGraph 7) 9).indepNum |
| `ShannonC7.Main` | `ShannonC7.c7_pow8_lower_s21` | theorem | theorem c7_pow8_lower_s21 : 12143 ≤ (strongPowPi (SimpleGraph.cycleGraph 7) 8).indepNum |
| `ShannonC7.Main` | `ShannonC7.c7_pow9_lower_s21` | theorem | theorem c7_pow9_lower_s21 : 39676 ≤ (strongPowPi (SimpleGraph.cycleGraph 7) 9).indepNum |
| `ShannonC7.Main` | `ShannonC7.c7_pow9_lower_s21c2` | theorem | theorem c7_pow9_lower_s21c2 : 39684 ≤ (strongPowPi (SimpleGraph.cycleGraph 7) 9).indepNum |
| `ShannonC7.Main` | `ShannonC7.c7_pow10_lower` | theorem | theorem c7_pow10_lower : 134753 ≤ (strongPowPi (SimpleGraph.cycleGraph 7) 10).indepNum |
| `ShannonC7.Main` | `ShannonC7.c7_pow15_lower` | theorem | theorem c7_pow15_lower : 49496279 ≤ (strongPowPi (SimpleGraph.cycleGraph 7) 15).indepNum |
| `ShannonC7.Main` | `ShannonC7.c7_pow16_lower` | theorem | theorem c7_pow16_lower : 150928469 ≤ (strongPowPi (SimpleGraph.cycleGraph 7) 16).indepNum |
| `ShannonC7.Main` | `ShannonC7.c7_pow17_lower` | theorem | theorem c7_pow17_lower : 499837158 ≤ (strongPowPi (SimpleGraph.cycleGraph 7) 17).indepNum |
| `ShannonC7.Main` | `ShannonC7.c7_pow18_lower` | theorem | theorem c7_pow18_lower : 1638223423 ≤ (strongPowPi (SimpleGraph.cycleGraph 7) 18).indepNum |
| `ShannonC7.Main` | `ShannonC7.c7_pow18_lower_s21c2` | theorem | theorem c7_pow18_lower_s21c2 : 1643048719 ≤ (strongPowPi (SimpleGraph.cycleGraph 7) 18).indepNum |
| `ShannonC7.Main` | `ShannonC7.c7_pow19_lower` | theorem | theorem c7_pow19_lower : 5352795852 ≤ (strongPowPi (SimpleGraph.cycleGraph 7) 19).indepNum |
| `ShannonC7.Main` | `ShannonC7.c7_pow19_lower_s21c2` | theorem | theorem c7_pow19_lower_s21c2 : 5359696580 ≤ (strongPowPi (SimpleGraph.cycleGraph 7) 19).indepNum |
| `ShannonC7.Main` | `ShannonC7.c7_pow20_lower` | theorem | theorem c7_pow20_lower : 18184254657 ≤ (strongPowPi (SimpleGraph.cycleGraph 7) 20).indepNum |
| `ShannonC7.Main` | `ShannonC7.c7_pow20_lower_w26` | theorem | theorem c7_pow20_lower_w26 : 18184849857 ≤ (strongPowPi (SimpleGraph.cycleGraph 7) 20).indepNum |
| `ShannonC7.Main` | `ShannonC7.c7_pow2_prod_c5_lower` | theorem | theorem c7_pow2_prod_c5_lower : 23 ≤ ((strongPowPi (SimpleGraph.cycleGraph 7) 2) ⊠ SimpleGraph.cycleGraph 5).indepNum |
| `ShannonC7.Main` | `ShannonC7.c7_compl_sandwich_s20` | theorem | theorem c7_compl_sandwich_s20 : (c7_compl_lower_num_s20 : ℝ) / (c7_compl_lower_den_s20 : ℝ) ≤ shannonCapacity (SimpleGraph.cycleGraph 7)ᶜ ∧ shannonCapacity (SimpleGraph.cycleGraph 7)ᶜ ≤ 1 + (Real.cos (Real.pi / 7))⁻¹ |
| `ShannonC7.Main` | `ShannonC7.c7_compl_lower_s20_strict_improvement` | theorem | theorem c7_compl_lower_s20_strict_improvement : (c7_compl_lower_num : ℝ) / (c7_compl_lower_den : ℝ) < (c7_compl_lower_num_s20 : ℝ) / (c7_compl_lower_den_s20 : ℝ) |
| `ShannonC7.Main` | `ShannonC7.c7_pow3_prod_c5_lower` | theorem | theorem c7_pow3_prod_c5_lower : 74 ≤ ((strongPowPi (SimpleGraph.cycleGraph 7) 3) ⊠ SimpleGraph.cycleGraph 5).indepNum |
| `ShannonC7.Main` | `ShannonC7.c5_prod_c7_pow4_lower` | theorem | theorem c5_prod_c7_pow4_lower : 236 ≤ (SimpleGraph.cycleGraph 5 ⊠ strongPowPi (SimpleGraph.cycleGraph 7) 4).indepNum |
| `ShannonC7.Main` | `ShannonC7.c7_compl_linear_vs_nonlinear_gap` | theorem | theorem c7_compl_linear_vs_nonlinear_gap : linearShannonCapacity C7ᶜ = (7 : ℝ) ^ ((1 : ℝ) / 3) ∧ linearShannonCapacity C7ᶜ < shannonCapacity (SimpleGraph.cycleGraph 7)ᶜ |
| `ShannonC7.Tests.AlphaC7QuadTests` | `ShannonC7.Tests.alpha_c7_pow4_le_114_contract` | theorem | theorem alpha_c7_pow4_le_114_contract : (strongPowPi (SimpleGraph.cycleGraph 7) 4).indepNum ≤ 114 |
| `ShannonC7.Tests.AlphaC7QuadTests` | `ShannonC7.Tests.alpha_c7_pow5_le_399_contract` | theorem | theorem alpha_c7_pow5_le_399_contract : (strongPowPi (SimpleGraph.cycleGraph 7) 5).indepNum ≤ 399 |
| `ShannonC7.Tests.AlphaC7QuadTests` | `ShannonC7.Tests.alpha_c7_pow4_lt_115` | theorem | theorem alpha_c7_pow4_lt_115 : (strongPowPi (SimpleGraph.cycleGraph 7) 4).indepNum < 115 |
| `ShannonC7.Tests.AlphaC7QuadTests` | `ShannonC7.Tests.alpha_c7_pow5_lt_401` | theorem | theorem alpha_c7_pow5_lt_401 : (strongPowPi (SimpleGraph.cycleGraph 7) 5).indepNum < 401 |
| `ShannonC7.Tests.AlphaC7QuadTests` | `ShannonC7.Tests.alpha_c7_pow5_via_pow4_lifting` | theorem | theorem alpha_c7_pow5_via_pow4_lifting : (strongPowPi (SimpleGraph.cycleGraph 7) 5).indepNum ≤ 399 |
| `ShannonC7.Tests.AsymptoticSpectrumProbeTests` | `ShannonC7.Tests.contract_vrana_vt` | private theorem | private theorem contract_vrana_vt.{u} {V : Type u} [Fintype V] [Nonempty V] {G : SimpleGraph V} (hvt : IsVertexTransitive G) (Φ : (V → ℝ) → ℝ) (hconc : ∀ {ι : Type u} [Fintype ι] (s : Finset ι) (w : ι → ℝ) (Q : ι → V → ℝ), (∀ i ∈ s, 0 ≤ w i) → (∑ i ∈ s, w i = 1) → (∀ i ∈ s, (∀ v, 0 ≤ Q i v) ∧ ∑ v… |
| `ShannonC7.Tests.CoreTests` | `ShannonC7.Tests.emptyGraph_shannonCapacity_eq_zero` | theorem | theorem emptyGraph_shannonCapacity_eq_zero : shannonCapacity (⊥ : SimpleGraph Empty) = 0 |
| `ShannonC7.Tests.CoreTests` | `ShannonC7.Tests.strongPow_c7_zero_indepNum` | theorem | theorem strongPow_c7_zero_indepNum : (strongPow C7 0).indepNum = 1 |
| `ShannonC7.Tests.CoreTests` | `ShannonC7.Tests.strongPowPi_c7_zero_indepNum` | theorem | theorem strongPowPi_c7_zero_indepNum : (strongPowPi C7 0).indepNum = 1 |
| `ShannonC7.Tests.FrontierLowerTests` | `ShannonC7.Tests.test_prodXupg2_live_d10` | theorem | theorem test_prodXupg2_live_d10 : (basePart5D.prodXupg2 basePart5D).asymProfile = frontierBaseProfile.prodXupg2 frontierBaseProfile |
| `ShannonC7.Tests.FrontierLowerTests` | `ShannonC7.Tests.test_flip_live_d5` | theorem | theorem test_flip_live_d5 : basePart5D.flip.asymProfile = frontierBaseProfile.flip |
| `ShannonC7.Tests.FrontierLowerTests` | `ShannonC7.Tests.testGamma6Terms_indep` | theorem | theorem testGamma6Terms_indep : gamma6QuadListIndepBool testGamma6Terms = true |
| `ShannonC7.Tests.FrontierLowerTests` | `ShannonC7.Tests.test_gamma6Pow4_live_d20` | theorem | theorem test_gamma6Pow4_live_d20 : gamma6QuadListWeight frontierBaseProfile frontierBaseProfile frontierBaseProfile frontierBaseProfile testGamma6Terms ≤ (strongPowPi (SimpleGraph.cycleGraph 7) 20).indepNum |
| `ShannonC7.Tests.LinearPrimeCayleyTests` | `ShannonC7.Tests.k7_nonEdges_card` | private theorem | private theorem k7_nonEdges_card : (cayleyNonEdges 7 (Finset.univ.erase 0)).card = 0 |
| `ShannonC7.Tests.LowerEngineTests` | `ShannonC7.Tests.test_heteroDAG_live_d10` | theorem | theorem test_heteroDAG_live_d10 : 134753 ≤ (strongPow C7 10).indepNum |
| `ShannonC7.Tests.LowerEngineTests` | `ShannonC7.Tests.test_heteroDAG_terminal_live_d10` | theorem | theorem test_heteroDAG_terminal_live_d10 : 134753 ≤ (strongPow C7 10).indepNum |
| `ShannonC7.Tests.LowerEngineTests` | `ShannonC7.Tests.c7_1_nodup` | private theorem | private theorem c7_1_nodup : (c7_1_ports.map Prod.fst).Nodup |
| `ShannonC7.Tests.LowerEngineTests` | `ShannonC7.Tests.c7_1_gadget_profile` | private theorem | private theorem c7_1_gadget_profile : c7_1_gadget.asymProfile = ⟨3, 1, 2, 2, 0, 0, by decide, by decide⟩ |
| `ShannonC7.Tests.LowerEngineTests` | `ShannonC7.Tests.test_c7_1_gadget_profile` | theorem | theorem test_c7_1_gadget_profile : ∃ g : HeteroGadget (strongPow C7 1), g.asymProfile = ⟨3, 1, 2, 2, 0, 0, by decide, by decide⟩ |
| `ShannonC7.Tests.LowerEngineTests` | `ShannonC7.Tests.test_c7_1_portSystem_prod` | theorem | theorem test_c7_1_portSystem_prod : ∃ ps : PortSystem (strongPow C7 1 ⊠ strongPow C7 1) Bool, ps.profile.a = 8 |
| `ShannonC7.Tests.LowerEngineTests` | `ShannonC7.Tests.test_c7_1_oneSidedTerminal` | theorem | theorem test_c7_1_oneSidedTerminal : 9 ≤ (strongPow C7 1 ⊠ strongPow C7 1).indepNum |
| `ShannonC7.Tests.LowerEngineTests` | `ShannonC7.Tests.l2d_I_indep` | private theorem | private theorem l2d_I_indep : l2d_I.isIndep = true |
| `ShannonC7.Tests.LowerEngineTests` | `ShannonC7.Tests.l2d_P0_indep` | private theorem | private theorem l2d_P0_indep : l2d_P0.isIndep = true |
| `ShannonC7.Tests.LowerEngineTests` | `ShannonC7.Tests.l2d_P1_indep` | private theorem | private theorem l2d_P1_indep : l2d_P1.isIndep = true |
| `ShannonC7.Tests.LowerEngineTests` | `ShannonC7.Tests.l2d_nodupOut` | private theorem | private theorem l2d_nodupOut : (l2d_portsOut.map Prod.fst).Nodup |
| `ShannonC7.Tests.LowerEngineTests` | `ShannonC7.Tests.l2d_checkOut` | private theorem | private theorem l2d_checkOut : checkPortTriples l2d_I l2d_P0 l2d_P1 l2d_portsOut = true |
| `ShannonC7.Tests.LowerEngineTests` | `ShannonC7.Tests.l2d_cardP0` | private theorem | private theorem l2d_cardP0 : l2d_P0.card = l2d_portsOut.length |
| `ShannonC7.Tests.LowerEngineTests` | `ShannonC7.Tests.l2d_cardP1` | private theorem | private theorem l2d_cardP1 : l2d_P1.card = l2d_portsOut.length |
| `ShannonC7.Tests.LowerEngineTests` | `ShannonC7.Tests.l2d_X_indep` | private theorem | private theorem l2d_X_indep : l2d_X.isIndep = true |
| `ShannonC7.Tests.LowerEngineTests` | `ShannonC7.Tests.l2d_disjX` | private theorem | private theorem l2d_disjX : Trie7.disjointCommonNbr l2d_P0 l2d_P1 l2d_X = true |
| `ShannonC7.Tests.LowerEngineTests` | `ShannonC7.Tests.l2d_Q0_indep` | private theorem | private theorem l2d_Q0_indep : l2d_Q0.isIndep = true |
| `ShannonC7.Tests.LowerEngineTests` | `ShannonC7.Tests.l2d_Q1_indep` | private theorem | private theorem l2d_Q1_indep : l2d_Q1.isIndep = true |
| `ShannonC7.Tests.LowerEngineTests` | `ShannonC7.Tests.l2d_nodupInt` | private theorem | private theorem l2d_nodupInt : (l2d_portsInt.map Prod.fst).Nodup |
| `ShannonC7.Tests.LowerEngineTests` | `ShannonC7.Tests.l2d_checkInt` | private theorem | private theorem l2d_checkInt : checkPortTriples l2d_X l2d_Q0 l2d_Q1 l2d_portsInt = true |
| `ShannonC7.Tests.LowerEngineTests` | `ShannonC7.Tests.l2d_cardQ0` | private theorem | private theorem l2d_cardQ0 : l2d_Q0.card = l2d_portsInt.length |
| `ShannonC7.Tests.LowerEngineTests` | `ShannonC7.Tests.l2d_cardQ1` | private theorem | private theorem l2d_cardQ1 : l2d_Q1.card = l2d_portsInt.length |
| `ShannonC7.Tests.LowerEngineTests` | `ShannonC7.Tests.l2d_intOut` | private theorem | private theorem l2d_intOut : checkIntPortsOutside l2d_P0 l2d_P1 l2d_portsInt = true |
| `ShannonC7.Tests.LowerEngineTests` | `ShannonC7.Tests.l2d_Y_indep` | private theorem | private theorem l2d_Y_indep : l2d_Y.isIndep = true |
| `ShannonC7.Tests.LowerEngineTests` | `ShannonC7.Tests.l2d_disjY_int` | private theorem | private theorem l2d_disjY_int : Trie7.disjointCommonNbr l2d_Q0 l2d_Q1 l2d_Y = true |
| `ShannonC7.Tests.LowerEngineTests` | `ShannonC7.Tests.l2d_disjY_out` | private theorem | private theorem l2d_disjY_out : Trie7.disjointCommonNbr l2d_P0 l2d_P1 l2d_Y = true |
| `ShannonC7.Tests.LowerEngineTests` | `ShannonC7.Tests.test_layeredTuple_live_upgrade_2D` | theorem | theorem test_layeredTuple_live_upgrade_2D : ∃ L : LayeredTuple (strongPow C7 2), L.layeredProfile.outer.c = 7 ∧ (L.upgradeProd L).asymProfile.c = 52 ∧ (L.upgradeProd L).asymProfile.d = 52 ∧ L.layeredProfile.outer.c ^ 2 < (L.upgradeProd L).asymProfile.c |
| `ShannonC7.Tests.MinrankLowerTests` | `ShannonC7.Tests.id_pow2_exceeds_lovasz_sq` | theorem | theorem id_pow2_exceeds_lovasz_sq : lovaszThetaC7 ^ 2 < ((1 : Matrix (Fin 2 → Fin 7) (Fin 2 → Fin 7) ℚ).rank : ℝ) |
| `ShannonC7.Tests.MinrankLowerTests` | `ShannonC7.Tests.id_pow3_minrank_ge_35` | theorem | theorem id_pow3_minrank_ge_35 : 35 ≤ (1 : Matrix (Fin 3 → Fin 7) (Fin 3 → Fin 7) (ZMod 2)).rank |
| `ShannonC7.Tests.SlicePotentialBarrierTests` | `ShannonC7.Tests.empty_bot_indepNum` | private lemma | private lemma empty_bot_indepNum : (⊥ : SimpleGraph Empty).indepNum = 0 |
| `ShannonC7.Tests.SlicePotentialBarrierTests` | `ShannonC7.Tests.punit_bot_indepNum` | private lemma | private lemma punit_bot_indepNum : (⊥ : SimpleGraph PUnit).indepNum = 1 |
| `ShannonC7.Tests.SlicePotentialBarrierTests` | `ShannonC7.Tests.top_fin5_indepNum` | private lemma | private lemma top_fin5_indepNum : (⊤ : SimpleGraph (Fin 5)).indepNum = 1 |
| `ShannonC7.Tests.SlicePotentialBarrierTests` | `ShannonC7.Tests.c7SStar_isIndepSet` | private lemma | private lemma c7SStar_isIndepSet : C7.IsIndepSet (c7SStar : Set (ZMod 7)) |
| `ShannonC7.Tests.StructuralTests` | `ShannonC7.Tests.empty_fracCliqueCoverNum_eq_zero` | theorem | theorem empty_fracCliqueCoverNum_eq_zero : fracCliqueCoverNum (⊥ : SimpleGraph Empty) = 0 |
| `ShannonC7.Tests.StructuralTests` | `ShannonC7.Tests.punit_bot_fracCliqueCoverNum_eq_one` | theorem | theorem punit_bot_fracCliqueCoverNum_eq_one : fracCliqueCoverNum (⊥ : SimpleGraph PUnit) = 1 |
| `ShannonC7.Tests.StructuralTests` | `ShannonC7.Tests.fin5_top_fracCliqueCoverNum_eq_one` | theorem | theorem fin5_top_fracCliqueCoverNum_eq_one : fracCliqueCoverNum (⊤ : SimpleGraph (Fin 5)) = 1 |
| `ShannonC7.Tests.StructuralTests` | `ShannonC7.Tests.c7_lexBlowup_two_has_seven_clique_cover` | theorem | theorem c7_lexBlowup_two_has_seven_clique_cover : HasCliqueCover (lexIndepBlowup (SimpleGraph.cycleGraph 7) 2) 7 |
| `ShannonC7.Tests.UpperTests` | `ShannonC7.Tests.topGraph_shannonCapacity_le_one` | theorem | theorem topGraph_shannonCapacity_le_one {V : Type*} [Fintype V] : shannonCapacity (⊤ : SimpleGraph V) ≤ 1 |
| `ShannonC7.Tests.UpperTests` | `ShannonC7.Tests.punit_bot_shannonCapacity_le_one` | theorem | theorem punit_bot_shannonCapacity_le_one : shannonCapacity (⊥ : SimpleGraph PUnit) ≤ 1 |
| `ShannonC7.Tests.UpperTests` | `ShannonC7.Tests.fin3_bot_shannonCapacity_le_three_via_orthonormalRep` | theorem | theorem fin3_bot_shannonCapacity_le_three_via_orthonormalRep : shannonCapacity (⊥ : SimpleGraph (Fin 3)) ≤ 3 |
| `ShannonC7.Tests.UpperTests` | `ShannonC7.Tests.bot_shannonCapacity_le_card_via_haemers_rat` | theorem | theorem bot_shannonCapacity_le_card_via_haemers_rat (V : Type*) [Fintype V] [DecidableEq V] : shannonCapacity (⊥ : SimpleGraph V) ≤ (Fintype.card V : ℝ) |
| `ShannonC7.Tests.UpperTests` | `ShannonC7.Tests.top_shannonCapacity_le_one_via_haemers_zmod2` | theorem | theorem top_shannonCapacity_le_one_via_haemers_zmod2 (V : Type*) [Fintype V] : shannonCapacity (⊤ : SimpleGraph V) ≤ 1 |
| `verify/e2e_audit.lean` | `E2EAudit.c7Textbook_eq_cycleGraph7` | theorem | theorem c7Textbook_eq_cycleGraph7 : c7Textbook = SimpleGraph.cycleGraph 7 |
| `verify/e2e_audit.lean` | `E2EAudit.iso_indepNum_le` | private lemma | private lemma iso_indepNum_le {V W : Type*} [Fintype V] [Fintype W] {G : SimpleGraph V} {H : SimpleGraph W} (f : G ≃g H) : G.indepNum ≤ H.indepNum |
| `verify/e2e_audit.lean` | `E2EAudit.iso_indepNum_eq` | theorem | theorem iso_indepNum_eq {V W : Type*} [Fintype V] [Fintype W] {G : SimpleGraph V} {H : SimpleGraph W} (e : G ≃g H) : G.indepNum = H.indepNum |
| `verify/e2e_audit.lean` | `E2EAudit.textbook_indepNum_eq_project` | theorem | theorem textbook_indepNum_eq_project (d : ℕ) : (strongPowC7Textbook d).indepNum = (ShannonC7.strongPowPi (SimpleGraph.cycleGraph 7) d).indepNum |
| `verify/e2e_audit.lean` | `E2EAudit.one_le_indepNum_textbook` | private lemma | private lemma one_le_indepNum_textbook (d : ℕ) : 1 ≤ (strongPowC7Textbook d).indepNum |
| `verify/e2e_audit.lean` | `E2EAudit.indepNum_textbook_le` | private lemma | private lemma indepNum_textbook_le (d : ℕ) : (strongPowC7Textbook d).indepNum ≤ 7 ^ d |
| `verify/e2e_audit.lean` | `E2EAudit.append_injective` | private lemma | private lemma append_injective {α : Type*} {m n : ℕ} : Function.Injective (fun p : (Fin m → α) × (Fin n → α) => Fin.append p.1 p.2) |
| `verify/e2e_audit.lean` | `E2EAudit.indepNum_textbook_supermult` | private lemma | private lemma indepNum_textbook_supermult (m n : ℕ) : (strongPowC7Textbook m).indepNum * (strongPowC7Textbook n).indepNum ≤ (strongPowC7Textbook (m + n)).indepNum |
| `verify/e2e_audit.lean` | `E2EAudit.shannonSetTextbook_nonempty` | private lemma | private lemma shannonSetTextbook_nonempty : shannonSetTextbook.Nonempty |
| `verify/e2e_audit.lean` | `E2EAudit.shannonSetTextbook_bddAbove` | private lemma | private lemma shannonSetTextbook_bddAbove : BddAbove shannonSetTextbook |
| `verify/e2e_audit.lean` | `E2EAudit.textbook_tendsto` | theorem | theorem textbook_tendsto : Filter.Tendsto (fun d : ℕ => ((strongPowC7Textbook d).indepNum : ℝ) ^ (1 / (d : ℝ))) Filter.atTop (nhds shannonCapacityTextbook) |
| `verify/e2e_audit.lean` | `E2EAudit.textbook_eq_project` | theorem | theorem textbook_eq_project : shannonCapacityTextbook = ShannonC7.shannonCapacity (SimpleGraph.cycleGraph 7) |
| `verify/e2e_audit.lean` | `E2EAudit.ten_pow_12_eq` | private lemma | private lemma ten_pow_12_eq : (10 : ℝ) ^ (12 : ℕ) = (1000000000000 : ℝ) |
| `verify/e2e_audit.lean` | `E2EAudit.audit_textbook_alpha_pow1` | theorem | theorem audit_textbook_alpha_pow1 : (strongPowC7Textbook 1).indepNum = 3 |
| `verify/e2e_audit.lean` | `E2EAudit.audit_textbook_alpha_pow2` | theorem | theorem audit_textbook_alpha_pow2 : (strongPowC7Textbook 2).indepNum = 10 |
| `verify/e2e_audit.lean` | `E2EAudit.audit_textbook_alpha_pow3` | theorem | theorem audit_textbook_alpha_pow3 : (strongPowC7Textbook 3).indepNum = 33 |
| `verify/e2e_audit.lean` | `E2EAudit.audit_alpha_pow3_not_34` | theorem | theorem audit_alpha_pow3_not_34 : ¬ (34 ≤ (strongPowC7Textbook 3).indepNum) |
| `verify/e2e_audit.lean` | `E2EAudit.audit_lovaszThetaC7_formula` | theorem | theorem audit_lovaszThetaC7_formula : ShannonC7.lovaszThetaC7 = (7 * Real.cos (Real.pi / 7)) / (1 + Real.cos (Real.pi / 7)) |
| `verify/e2e_audit.lean` | `E2EAudit.audit_c7_lower_den_pos` | theorem | theorem audit_c7_lower_den_pos : 0 < ShannonC7.c7_lower_den_w2b |
| `verify/e2e_audit.lean` | `E2EAudit.audit_c7_lower_floor` | theorem | theorem audit_c7_lower_floor : 3258805369885 * ShannonC7.c7_lower_den_w2b ≤ ShannonC7.c7_lower_num_w2b * 1000000000000 |
| `verify/e2e_audit.lean` | `E2EAudit.audit_c7_lower_lt_upper` | theorem | theorem audit_c7_lower_lt_upper : ShannonC7.c7_lower_num_w2b * 1000000000000 < 3317667207395 * ShannonC7.c7_lower_den_w2b |
| `verify/e2e_audit.lean` | `E2EAudit.audit_textbook_sandwich` | theorem | theorem audit_textbook_sandwich : (3258805369885 : ℝ) / 1000000000000 ≤ shannonCapacityTextbook ∧ shannonCapacityTextbook ≤ (7 * Real.cos (Real.pi / 7)) / (1 + Real.cos (Real.pi / 7)) |
| `verify/e2e_audit.lean` | `E2EAudit.audit_textbook_pow8_lower` | theorem | theorem audit_textbook_pow8_lower : 12119 ≤ (strongPowC7Textbook 8).indepNum |
| `verify/e2e_audit.lean` | `E2EAudit.audit_textbook_pow9_lower` | theorem | theorem audit_textbook_pow9_lower : 39652 ≤ (strongPowC7Textbook 9).indepNum |
| `verify/e2e_audit.lean` | `E2EAudit.audit_textbook_pow10_lower` | theorem | theorem audit_textbook_pow10_lower : 134753 ≤ (strongPowC7Textbook 10).indepNum |
| `verify/e2e_audit.lean` | `E2EAudit.audit_textbook_pow15_lower` | theorem | theorem audit_textbook_pow15_lower : 49496279 ≤ (strongPowC7Textbook 15).indepNum |
| `verify/e2e_audit.lean` | `E2EAudit.audit_textbook_pow16_lower` | theorem | theorem audit_textbook_pow16_lower : 150928469 ≤ (strongPowC7Textbook 16).indepNum |
| `verify/e2e_audit.lean` | `E2EAudit.audit_textbook_pow17_lower` | theorem | theorem audit_textbook_pow17_lower : 499837158 ≤ (strongPowC7Textbook 17).indepNum |
| `verify/e2e_audit.lean` | `E2EAudit.audit_textbook_pow18_lower` | theorem | theorem audit_textbook_pow18_lower : 1638223423 ≤ (strongPowC7Textbook 18).indepNum |
| `verify/e2e_audit.lean` | `E2EAudit.audit_textbook_pow19_lower` | theorem | theorem audit_textbook_pow19_lower : 5352795852 ≤ (strongPowC7Textbook 19).indepNum |
| `verify/e2e_audit.lean` | `E2EAudit.audit_textbook_pow20_lower` | theorem | theorem audit_textbook_pow20_lower : 18184254657 ≤ (strongPowC7Textbook 20).indepNum |
| `verify/e2e_audit.lean` | `E2EAudit.audit_oddCycle_upper_at` | private theorem | private theorem audit_oddCycle_upper_at (k : ℕ) (hk : 1 ≤ k) : ShannonC7.shannonCapacity (SimpleGraph.cycleGraph (2 * k + 1)) ≤ ((2 * (k : ℝ) + 1) * Real.cos (Real.pi / (2 * (k : ℝ) + 1))) / (1 + Real.cos (Real.pi / (2 * (k : ℝ) + 1))) |

## 5. Inventory files

- [workers/p5-w01/inventory.json](workers/p5-w01/inventory.json)
- [workers/p5-w02/inventory.json](workers/p5-w02/inventory.json)
- [workers/p5-w03/inventory.json](workers/p5-w03/inventory.json)
- [workers/p5-w04/inventory.json](workers/p5-w04/inventory.json)
- [workers/p5-w05/inventory.json](workers/p5-w05/inventory.json)
- [workers/p5-w06/inventory.json](workers/p5-w06/inventory.json)
- [workers/p5-w07/inventory.json](workers/p5-w07/inventory.json)
- [workers/p5-w08/inventory.json](workers/p5-w08/inventory.json)

## 6. Staging logs and hygiene

- [logs/mathlib_cache_get.log](logs/mathlib_cache_get.log) exit=0
- [logs/staging_build_defs_cycle.log](logs/staging_build_defs_cycle.log) exit=0
- [logs/staging_build_upper_fekete.log](logs/staging_build_upper_fekete.log) exit=0
- [logs/staging_build_structural_complement.log](logs/staging_build_structural_complement.log) exit=0
- `__pycache__` dirs under pod: none
- ELF binaries outside `.lake`: none

## 7. Status vocabulary / honest scope

- `proved (Lean)` entries refer only to theorems compiled in the named scratch module with the captured log. `sorry`/`admit`/`native_decide`/custom axioms are absent from passing logs.
- Inventory entries are documentation of read-only existing declarations, not new proofs.
- No gate-surviving candidate existed at Round-1 writing time; no unverified prose was formalized as a theorem. Candidate/lemma queue is ready for post-sync formalization.

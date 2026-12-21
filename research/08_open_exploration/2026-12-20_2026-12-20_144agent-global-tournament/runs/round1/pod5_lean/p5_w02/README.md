# `p5_w02` — Read-Only Inventory of Reusable `ShannonC7/` Definitions & Theorems

**Pod:** `pod5_lean`  
**Mode:** Read-only static audit (`ShannonC7/` untouched; verified via `script.py` -> `output.json`)  
**Candidate status:** Not a $\Theta(C_7)$ upper- or lower-bound candidate (`is_candidate: false`, `gate_passed: false`).

## Scope & Files Produced

- [`shannonc7_inventory.json`](shannonc7_inventory.json) — machine-readable inventory of all 9 requested `ShannonC7/` modules (5,012 lines, 258,238 bytes, **171 public** declarations, **38 private** declarations, **7 structures** with verbatim fields, exact Lean type signatures, line numbers, docstrings, SHA-256 hashes, imports, notations, and external cross-module dependency map).
- [`script.py`](script.py) — runnable verification script asserting zero modified/staged/untracked files in `ShannonC7/`, exact SHA-256/line/byte/declaration match against `shannonc7_inventory.json`, and zero forbidden tokens (`sorry`, `admit`, `native_decide`, `partial`, `axiom`) outside comments.
- [`output.json`](output.json) — captured output of `script.py`.
- [`submission.json`](submission.json) — tournament submission metadata.

## Summary of Audited Modules

| Module | Lines | Public | Private | Key Reusable Primitives / Theorems | Closest Obstruction Buckets |
|---|---:|---:|---:|---|---|
| `Defs.lean` | 345 | 34 | 0 | `strongProd` (`⊠`), `strongPow`, `strongPowPi`, `strongPowEquivPi`, `indepNum_mul_le`, `shannonCapacity`, `shannonCapacity_le` | — (foundation) |
| `ComplementDuality.lean` | 112 | 6 | 0 | `SubmultGraphFunctional`, `complement_duality_bottleneck`, `c7_compl_lovaszTheta_le`, `no_functional_le_lovasz_beats_c7` | 3 |
| `Lovasz.lean` | 398 | 17 | 1 | `posSemidef_allOnes`, `posSemidef_gram_inner`, `posSemidef_cos_sub`, `LovaszCert` (+ `unit`, `prod`, `pow`, `ofOrthonormalRep`), `shannonCapacity_le_of_cert`, `c5_shannonCapacity_eq_sqrt_five` | 3 |
| `LovaszC7.lean` | 560 | 8 | 8 | `lovaszThetaC7`, `oddCycleLovaszCert`, `c7LovaszCert`, `oddCycle_upper_lovasz`, `c7_upper_lovasz`, `oddCycleComplLovaszCert`, `c7_compl_upper_lovasz` | 3 |
| `Haemers.lean` | 185 | 11 | 0 | `IsFittingMatrix`, `exists_mul_eq_of_rank`, `rank_kronecker_le`, `kroneckerPow`, `shannonCapacity_le_haemers_rank`, `haemers_minrank_c7_ge_four` | 2, 16 |
| `AsymptoticSpectrumProbe.lean` | 1056 | 16 | 16 | `LovaszCert.lexIndepBlowup`, `lovaszTheta_lexIndepBlowup` (B3), `ProjRep`, `projRank_ge_fracHaemers`, `projRank_ge_lovaszTheta`, `pow_schrijverTheta_eq_of_nonneg_primal` (B5), `c7_pow_schrijverTheta_eq`, `vrana_vt_simplex_collapse` (B2) | 2, 3, 10, 16 |
| `ConicSubmultCollapse.lean` | 1524 | 26 | 12 | `Z_E2`, `IsCopositiveMatrix`, `TensorClosedCopositiveFamily`, `tensor_closed_copositive_collapse`, `lovaszTheta_c7_eq`, `lovaszTheta_le_of_psd_slack`, `A3` counterexample, `tensor_power_copositive_iff`, `asymmetric_fitting_all_tensor_powers_copositive_ge_lovasz`, `c7_asymmetric_fitting_all_tensor_powers_copositive_ge_lovasz` | 3, 6, 10 |
| `ConvexCornerAndQuad113Reduction.lean` | 220 | 11 | 1 | `ConvexCorner`, `polarCorner`, `IsShiftInvariant`, `shiftAvg_mem`, `polarCorner_uniform_mul_le`, `vrana_convex_interp_uniform_ge`, `vrana_log_interp_uniform_ge`, `below_lovasz_forces_complement_gt`, `deficit3_two_consecutive_33`, `alpha_c7_pow5_le_395_of_pow4_le_113` | 3, 10 |
| `Main.lean` | 612 | 42 | 0 | `c7_shannonCapacity_tendsto`, `c7_shannonCapacity_sandwich` (`Wave26Lower` `3258840066218353/10^15 ≤ Θ(C₇) ≤ lovaszThetaC7`), `c7_lower_hierarchy_w26`, `c7_compl_sandwich`, `c7_pow{4..20}_lower*`, `c7_compl_linear_vs_nonlinear_gap`, `OpenQuestion_StrictGap`, `OpenQuestion_ExactValue` | 2, 3, 6, 10, 16, 24 |

## Reuse Spine & Key External Dependencies

For future Mathlib-backed modules that want to avoid pulling in giant record tables (`AlphaC7Quad.lean`, 22 MB):
- **Upper-bound & duality spine:** `Defs` → `Lovasz` → `LovaszC7`, `Defs` → `Haemers`, and `Defs` → `StructuralBounds` → `{ComplementDuality, AsymptoticSpectrumProbe, ConicSubmultCollapse}`.
- **Convex corner / `K=114` spine:** `Defs` + `LovaszC7` + `FinitePowerUpper` → `ConvexCornerAndQuad113Reduction`.
- Key symbols defined **outside** the 9 audited files (mapped with exact line numbers in `shannonc7_inventory.json` under `key_external_shannonc7_symbols`):
  - `ShannonC7/Fekete.lean`: `shannonCapacity_tendsto` (L91)
  - `ShannonC7/CubicBounds.lean`: `lovaszThetaC7_gt_three` (L73)
  - `ShannonC7/FinitePowerUpper.lean`: `alpha_c7_pow_succ_le_div` (L40)
  - `ShannonC7/StructuralBounds.lean`: `IsVertexTransitive` (L926), `lovaszThetaC7Compl` (L1288), `lovaszThetaC7_mul_compl` (L1310), `card_le_prod_compl_indepNum` (L1622), `lexIndepBlowup` (L1806), `lovaszTheta` (L2033), `schrijverTheta` (L2039), `schrijverTheta_le_lovaszTheta` (L2246), `lovaszTheta_le_of_cert` (L2252), `le_lovaszTheta_of_primal` (L2266), `le_schrijverTheta_of_primal` (L2272), `FracHaemersRep` (L3101), `fracHaemers` (L3109), `fracHaemers_c7` (L3811)
  - `ShannonC7/LinearPrimeCayley.lean`: `linearShannonCapacity` (L399)

## Honest Verification Status

- **Verified by exact deterministic script (`computer-assisted (exact arithmetic)`):** All 9 files match their SHA-256 hashes, line/byte counts, and verbatim declaration signatures; `ShannonC7/` has 0 modified, staged, or untracked files; 0 occurrences of `sorry`, `admit`, `native_decide`, `partial`, or `axiom` appear in code outside comments.
- **Not verified locally:** Lean compilation and `#print axioms` were **not** run in this environment because all 9 `ShannonC7/` files import `Mathlib.*` and no local `.lake/` Mathlib cache exists (only standalone Lean 4.32.2 at `/opt/homebrew/bin/lean`).
- **Closed-bucket note:** This audit catalogs existing proofs (including closed-bucket barrier theorems in Buckets 2, 3, 6, 10, 16, 24) and introduces no new relaxation or candidate.
- **What was killed:** Nothing new; prior formalizations themselves prove the Haemers (`minrk ≥ 4`), projective-rank (`≥ 7/2`), Schrijver `ϑ'`, vertex-transitive Vrana simplex, and tensor-closed copositive collapses.

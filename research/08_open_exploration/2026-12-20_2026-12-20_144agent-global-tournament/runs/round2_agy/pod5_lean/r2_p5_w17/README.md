# `r2_p5_w17` — Bucket 34: Hard-Core Neutral-Flip Count `N_0(d) = 5^d - 3^d` & `c_1..c_4` Wrapping-Girth Independence

**Verdict:** `proved (Lean)` (obstruction formalization; `is_candidate: false`, `gate_passed: false`).  
**Lean module:** [Bucket34NeutralFlips.lean](../staging/Bucket34NeutralFlips.lean) (standalone `Init`-only Lean 4.32.2, zero external imports, zero `sorry`, zero `admit`, zero `native_decide`, zero custom axioms).  
**Logs & verifier:** [compile_axiom.log](compile_axiom.log), [script.py](script.py), [output.json](output.json), [submission.json](submission.json).

## What Is Proved (Pure Lean 4.32.2 Kernel)

1. **Part A — Exact Neutral-Flip Theorem (`N0_7_eq`, `N0_5_eq`):**
   - For all `d : Nat` and `I_0(d) = {0, 2, 4}^d ⊂ Z_7^d` (independent set of size `3^d`), every `v ∈ Z_7^d` satisfies `|N[v] ∩ I_0(d)| = 2^{m_2(v)}` (`closedNbrInterCard_I0_7`), where `m_2(v) = |{j : v_j ∈ {1, 3}}|`.
   - Every neutral flip (`v ∉ I_0`, `|N[v] ∩ I_0| = 1`) has a unique conflict `w ∈ N[v] ∩ I_0` and swapping `w ↦ v` preserves both independence and cardinality `3^d` (`neutralFlip_7_swap`).
   - Exact count for all `d : Nat`: **`N_0(d) = 5^d - 3^d`** (`N0_7_eq`), table `d=1..7`: `[2, 16, 98, 544, 2882, 14896, 75938]` (`N0_7_table`).
   - `3^d < 5^d - 3^d` for all `d ≥ 2` (`N0_7_gt_ground_of_ge2`); at `d=7`, `75938 > 34 * 2187` (`N0_7_d7_ratio_gt_34`).
   - Exact double-counting `∑_v |N[v] ∩ I_0(d)| = 9^d` (`sum_closedNbrInterCard_I0_7`) and `m_2`-stratum count `C(d, k) * 2^k * 5^{d-k}` (`countM2Stratum_7_eq`).
   - Calibration on `C_5^{⊠d}` (`I_0 = {0, 2}^d`): **`N_0(d) = 4^d - 2^d`** (`N0_5_eq`), table `d=1..5`: `[2, 12, 56, 240, 992]` (`N0_5_table`).

2. **Part B — Exact Wrapping-Girth Blindness of `c_1..c_4` (`c1_to_c4_indep_of_girth`):**
   - Exact finite-graph Mayer/Ursell theorems over `Int` for `k = 2, 3, 4` (`mayer_eq_ursell2`, `mayer_eq_ursell3`, `mayer_eq_ursell4`), with `ursell4` proved equal to the explicit 64-mask spanning-connected-subgraph sum (`ursell4_eq_subsetSum`).
   - Vertex-transitivity reduction (`totalUrsell{2,3,4}_eq_rooted`) plus exact coordinate-wise 1D arc-lifting bijection (`rootedUrsell{2,3,4}_eq_universal`) for all `n, m ≥ 5` and all `d : Nat`, proving `c_1..c_4` agree identically on `C_n^{⊠d}` and `C_m^{⊠d}` (completely independent of wrapping 7-cycles, 5-cycles, 9-cycles, etc.; specialized in `c1_to_c4_C5_eq_C7_eq_C9`).
   - Exact `d = 1` values (`universal_d1_values`): `(2! c_2, 3! c_3, 4! c_4) = (-3, 20, -210)`, i.e. `(c_1, c_2, c_3, c_4) = (1, -3/2, 10/3, -35/4)`.

3. **Part C — Sharpness at `k = 5` (`wrapping5Walks_diff_eq`, `exact_mayer_values_C5_C7_C9`):**
   - Over `{-1, 0, 1}^5`: `51` zero-sum (non-wrapping) walks, `53` mod-5 closed walks (`2` wrapping: `(+1)^5, (-1)^5`), `51` mod-7 closed walks (`0` wrapping).
   - For all `d : Nat`: `closed5Walks_5_eq` (`53^d`), `closed5Walks_7_eq` (`51^d`), `wrapping5Walks_diff_eq` (`53^d - 51^d`).
   - Exact zero-axiom kernel check (`exact_mayer_values_C5_C7_C9`) of `c_1..c_5` from the independence polynomials of `C_5, C_7, C_9, C_5^2, C_7^2`, confirming `c_5(C_5) - c_5(C_7) = -1/5` and `c_5(C_5^2) - c_5(C_7^2) = -104/5 = -(53^2 - 51^2)/10`.

## Exact Numerical Cross-Check (`script.py`)
- Exhaustive verification of `N_0(d)`, `|N[v] ∩ I_0| = 2^{m_2(v)}`, swap independence, `9^d` double-counting, and `m_2`-strata on `C_7` (`d=1..3`) and `C_5` (`d=1..4`).
- Exact `Fraction` recomputation of independence polynomials and `c_1..c_5` on `C_5, C_7, C_9, C_5^2, C_7^2`.
- Static hygiene and `#print axioms` audit: 23/23 headline theorems depend only on `[propext, Classical.choice, Quot.sound]` (with `exact_mayer_values_C5_C7_C9` depending on zero axioms).

## What Is NOT Claimed (Closed / Scope)
- Does **not** prove any upper bound on `Θ(C_7)` below `ϑ(C_7) = 3.3176672073940954`.
- Formalizes Bucket 34's combinatorial obstructions only (neutral-flip divergence kills naive Pirogov–Sinai around `I_0 = {0,2,4}^d`; finite-order Mayer coefficients `c_1..c_4` cannot distinguish `C_5^d`, `C_7^d`, `C_9^d`).

# Chunk 17 — `Beta-Mod256-Bitwise-Tensor-Functor` Report

- **Date:** 2026-12-23
- **Runtime:** `0.504 s` (single-threaded, `< 50 MB` RAM, max `n = 49`)
- **`results.json` SHA-256:** `5e5085dac88ea9c1b8f3d85ddfd893ddb83ac1556fda985d9812d8aa860a9073`
- **Any candidate passes all 3 gates?** `False`

## 1. 3-Gate Summary Table

| Candidate | Gate 1 | Gate 2 | Gate 3 | `C_5` | `C_7` | `G_27` | Verdict |
|---|---|---|---|---:|---:|---:|---|
| `PartA_Z256_Exact_Haemers_Rank` | True | True | False | 3.000000 | 4.000000 | 7.000000 | `FAIL_GATE3_COLLAPSES_TO_MINRK_F2` |
| `PartB_Modular_Lovasz_q1` | False | False | False | — | — | — | `FAIL_GATE1_KBAR3_OPNORM_2_LT_3` |
| `PartB_Modular_Lovasz_q8_mod256` | True | True | False | 2.236068 | 3.317667 | 9.000000 | `FAIL_GATE3_FROBENIUS_BARRIER_LOCKS_G_EQ_0` |
| `PartC_F1_Popcount_Gram_tr_over_lmax` | False | False | False | 1.666667 | 2.333333 | 2.454545 | `FAIL_GATE1_INVALID_ALPHA_BOUND_C7_2.333_LT_3` |
| `PartC_F1_Popcount_Gram_S1_over_cmin` | False | True | False | 2.490712 | 3.402584 | 6.818182 | `FAIL_GATE1_P3_1.9142_LT_2_AND_P6_4.0489_GT_3_AND_GATE3_3.4026` |
| `PartC_F1_XOR_Popcount_D_G` | False | False | False | 12.000000 | 24.000000 | 352.000000 | `FAIL_GATE1_NOT_STRONG_PRODUCT_MULTIPLICATIVE` |
| `PartC_F2_Z256_Ternary_3Tensor_c1_255` | True | True | False | 5.000000 | 7.000000 | — | `FAIL_GATE3_FLATTENING_RANK_FULL_N` |

## 2. Part A — Exact 2-Adic / `ℤ/256ℤ` Haemers Rank Collapse (`L = 0`)
- Exhaustive `minrk_{𝔽_2}(C_5) = 3`, `minrk_{𝔽_2}(C_7) = 4`, `rank_{𝔽_2}(I + G_{27}) = 7`.
- Exact integer `det(I_m - 2^{8-a} G) ≡ 1 (mod 2)` checks passed: `240/240`.
- Every exact mod-`2^8` Haemers factorization collapses to `k ≥ minrk_{𝔽_2}(G)` (`4 > ϑ(C_7)` on `C_7`).

## 3. Part B — Two-Error (`Z + 2^q G + L`) `Theorem 1.1 / 2.1` Audit
- **`K̄_3` `q=1` counterexample:** `‖J_3 + 2G‖_op = 2.000000 < 3` (fails Gate 1).
- **`q=8` (`mod 256`) Frobenius barrier:** For all 12 graphs (`n ≤ 49`), any nonzero non-edge lift `256 G_ij` gives `|1 + 256 G_ij| ≥ 255 > ϑ(G)`, locking `G = 0` and collapsing `φ_mod(G; 8) = ϑ(G)`.
- **`Theorem 1.1` `(α, β)` budget on `B_*(C_7)`:** best `1 - α - β = 0.732336` (feasible? `True`).

## 4. Part C — Bitwise Popcount / XOR / `ℤ/256ℤ` Functors
- **(F1) Popcount Gram `K_G = (I+A)^2`:** exact `K_{G⊠H} = K_G ⊗ K_H` verified on `C_5^2, C_7^2, C_7 ⊠ C̄_7`; XOR-popcount `D_G` fails exact `⊗` on all 3. `S_1/c_min`: `C_5 = 2.490712`, `C_7 = 3.402584`.
- **(F2) `uint8` ternary 3-tensor sweep (`c = 1..255`):** `C_5` min rank `𝔽_2=5`, `𝔽_3=5`; `C_7` min rank `𝔽_2=7`, `𝔽_3=7`; `C̄_7` min rank `𝔽_2=7`, `𝔽_3=7`.
- **(F3) `ℤ/256ℤ` & mod-`q'` parity-check lattice test (`Theorem 8.1`):**
  - `C_5^2_lin`: `rank_Fq=1/2`, `F_q` check=`True`, `ℤ/256ℤ` check=`False`, hits=`['5', '10', '15']`
  - `C_5^4_lin`: `rank_Fq=2/4`, `F_q` check=`True`, `ℤ/256ℤ` check=`False`, hits=`['5', '10', '15']`
  - `C_5^4_quad_kf`: `rank_Fq=3/4`, `F_q` check=`True`, `ℤ/256ℤ` check=`False`, hits=`['5', '10', '15']`
  - `C_5^4_asym_kf`: `rank_Fq=3/4`, `F_q` check=`True`, `ℤ/256ℤ` check=`False`, hits=`['5', '10', '15']`
  - `C_7^2_subgroup_7`: `rank_Fq=1/2`, `F_q` check=`True`, `ℤ/256ℤ` check=`False`, hits=`['7', '14']`
  - `C_7^2_opt_10`: `rank_Fq=2/2`, `F_q` check=`False`, `ℤ/256ℤ` check=`False`, hits=`[]`

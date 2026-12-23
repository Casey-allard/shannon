# Chunk 17 — `Alpha-Entropy-AllCuts-And-Joint-HU-LP` Report

- **Date:** 2026-12-23
- **Runtime:** `4.062 s` (single-threaded, `< 25 MB` RAM)
- **Codes analyzed:** `12` (all zero-conflict & submodularity verified)
- **`results.json` SHA-256:** `ef8df1598c2a491bae4445f36e27b5856f2b23769d71df76a76183443bcfa505`

## 1. Part A — Exact Non-Subgroup Shannon-Entropy All-Cuts Table (`12` Codes)

| Code | `q` | `d` | `M` | `M^{1/d}` | `Δ_X[d]` (fiber) | `Δ_X[d]/(3/7)^d` | `Λ_{d-1}` | `I_G(g_X)/(d√2)` | `I_G(Λ)/(d√2)` | Line `g_X` | `Λ` concave? |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `C_5^2_lin` | 5 | 2 | 5 | 2.2361 | 0.000000 | — | 1.000000 | 1.160964 | 0.500000 | 2.321928 | True |
| `C_5^4_lin` | 5 | 4 | 25 | 2.2361 | 0.000000 | — | 1.000000 | 1.160964 | 0.500000 | 4.643856 | True |
| `C_5^4_quad_kf` | 5 | 4 | 25 | 2.2361 | 0.000000 | — | 0.900000 | 1.227731 | 0.510896 | 6.165784 | True |
| `C_5^4_cubic_kf` | 5 | 4 | 25 | 2.2361 | 0.000000 | — | 0.875000 | 1.262827 | 0.523587 | 6.965784 | True |
| `C_5^4_asym_kf` | 5 | 4 | 25 | 2.2361 | 0.000000 | — | 0.960000 | 1.186301 | 0.503011 | 5.221399 | True |
| `C_7^2_subgroup_7` | 7 | 2 | 7 | 2.6458 | 0.000000 | 0.000× | 1.000000 | 1.403677 | 0.500000 | 2.807355 | True |
| `C_7^2_opt_10` | 7 | 2 | 10 | 3.1623 | 0.600000 | 3.267× | 0.926466 | 1.060964 | 0.463233 | 2.121928 | True |
| `C_7^3_M33` | 7 | 3 | 33 | 3.2075 | 0.242424 | 3.080× | 1.221030 | 1.270240 | 0.550248 | 5.080959 | True |
| `C_7^4_M108` | 7 | 4 | 108 | 3.2237 | 0.125000 | 3.705× | 1.267698 | 1.438553 | 0.621362 | 9.619663 | True |
| `C_7^5_M367` | 7 | 5 | 367 | 3.2579 | 0.022888 | 1.583× | 1.338269 | 1.580717 | 0.692822 | 15.789825 | False |
| `C_7^6_M1118` | 7 | 6 | 1118 | 3.2216 | 0.120751 | 19.487× | 1.136113 | 1.533702 | 0.651110 | 21.590861 | False |
| `C_7^7_M3686` | 7 | 7 | 3686 | 3.2323 | 0.109449 | 41.214× | 1.247304 | 1.480518 | 0.644671 | 20.629498 | False |

### Key Part A Diagnostics
- **`C_5` exact optimal fiber theorem:** `max |Δ_X[d]|` across all 5 optimal `C_5` codes = `0.000e+00`.
- **`C_7` real codes:** `min Δ_X[d]` across `C_7^{2..7}` = `0.022888` (`> 0` on all 6).
- **`C_5^4` line-cut `g_X` (non-subgroup Shannon MI):** lin `4.643856`, quad_kf `6.165784`, cubic_kf `6.965784`, asym_kf `5.221399`.
- **`C_7^2` line-cut `g_X`:** subgroup_7 `2.807355` vs opt_10 `2.121928`.
- **Any code violates `Δ_U[k] <= Δ_X[k] + 1`?** `True`

## 2. Part B — Provably-Sound `S_d`-Symmetric Joint `(h, u)` Polymatroid + Fiber LP (`C_7`)

| `d` | `max 2^{h_d/d}` | Beats `ϑ(C_7)`? | `at ϑ` feas? | `min Δ_X[d]` | `min Λ_{d-1}` | `min I_G(g_X)` | `min I_G(Λ)` | `at Θ_LB min Δ_X[d]` |
|---:|---:|---|---|---:|---:|---:|---:|---:|
| 2 | 3.162278 | True | False | INFEAS | INFEAS | INFEAS | INFEAS | INFEAS |
| 3 | 3.207534 | True | False | INFEAS | INFEAS | INFEAS | INFEAS | INFEAS |
| 4 | 3.317667 | False | True | 0.000000 | 0.000000 | 0.751682 | 0.063267 | 0.000000 |
| 5 | 3.317667 | False | True | 0.000000 | 0.000000 | 0.727477 | -0.000000 | 0.000000 |
| 6 | 3.317667 | False | True | 0.000000 | 0.000000 | 0.719854 | 0.000000 | 0.000000 |
| 7 | 3.317667 | False | True | 0.000000 | 0.000000 | 0.718878 | 0.000000 | 0.000000 |
| 8 | 3.317667 | False | True | 0.000000 | -0.000000 | 0.721006 | -0.000000 | 0.000000 |
| 10 | 3.317667 | False | True | 0.000000 | -0.000000 | 0.729187 | 0.000000 | 0.000000 |
| 12 | 3.317667 | False | True | 0.000000 | 0.000000 | 0.739143 | -0.000000 | 0.000000 |

### `C_5` LP Control

| `d` | `max 2^{h_d/d}` | `at √5` feas? | `min Δ_X[d]` |
|---:|---:|---|---:|
| 2 | 2.236068 | True | 0.000000 |
| 3 | 2.154435 | False | INFEAS |
| 4 | 2.236068 | True | 0.000000 |
| 5 | 2.236068 | True | 0.000000 |
| 6 | 2.236068 | True | 0.000000 |

## 3. Verdict
- **Non-subgroup `g_X` repairs submodularity?** `True`
- **Non-subgroup `g_X` is code-size monotone (no inflation on keyed-flat `C_5^4`)?** `False`
- **Provably-sound `(h, u)` LP beats `ϑ(C_7)` at `d = 2, 3` (from plugged-in `α(C_7^{2,3})`)?** `True`
- **Provably-sound `(h, u)` LP beats `ϑ(C_7)` for `d >= 4`?** `False`
- **Summary:** `SUBMODULAR_YES_NOT_MONOTONE_HU_LP_SATURATES_FOR_D_GE_4`

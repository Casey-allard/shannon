# Chunk 25 — `Beta-Clique-Space-Spectral-Duals-And-Atlas` Report

- **Date:** 2026-12-23
- **Runtime:** `20.001 s` (single-threaded, `< 35 MB` RAM)
- **`results.json` SHA-256:** `37e1425366228cb6319569f9a68790b89a810e9016b98f2c2f2a95b7b50ea495`

## 1. Part A — Clique-Space Spectral Duals (`phi_spec`, 12 Graphs)

| Graph | `ge_psd` | `eq_psd` | `ge_op` | `eq_op` |
|---|---:|---:|---:|---:|
| `K_2` | 1.000000 | 1.000000 | 1.000000 | 1.000000 |
| `P_3` | 2.000000 | infeas | 2.000000 | infeas |
| `P_6` | 3.333333 | 3.343146 | 3.257359 | 3.343146 |
| `C_5` | 2.360680 | 2.500000 | 2.236068 | 2.236068 |
| `C_7` | 3.457714 | 3.500000 | 3.317667 | 3.317667 |
| `Cbar_7` | 2.237841 | 2.333333 | 2.109916 | 2.109916 |
| `H_8` | 3.613075 | 3.653878 | 3.301694 | 3.301694 |
| `Hbar_8` | 3.200000 | 3.543871 | 3.000000 | 3.000000 |
| `G_27` | 9.000000 | 9.000000 | 9.000000 | 9.000000 |
| `C_5^2` | 5.901700 | 6.250000 | 5.000000 | 5.000000 |
| `C_7^2` | 12.102001 | 12.249998 | 11.006916 | 11.006916 |
| `C_7 x Cbar_7` | 8.068000 | 8.166667 | 7.000000 | 7.000000 |

### Gates

- `ge_psd`: `{'all_feasible': True, 'gate1_submult': False, 'gate2_C5': True, 'gate3_W32_3': False, 'all_pass': False, 'G27_beats_9': False}`
- `eq_psd`: `{'all_feasible': True, 'gate1_submult': True, 'gate2_C5': True, 'gate3_W32_3': False, 'all_pass': False, 'G27_beats_9': False}`
- `ge_op`: `{'all_feasible': True, 'gate1_submult': True, 'gate2_C5': True, 'gate3_W32_3': False, 'all_pass': False, 'G27_beats_9': False}`
- `eq_op`: `{'all_feasible': True, 'gate1_submult': True, 'gate2_C5': True, 'gate3_W32_3': False, 'all_pass': False, 'G27_beats_9': False}`

## 2. Part B — `rank(B) < n` & `vartheta_K` Atlas

| Graph | `n` | `|K|` | `rank(B)` | `alpha` | `||BB^+1_I - 1_I||` | `vartheta` | `vartheta_K` |
|---|---:|---:|---:|---:|---:|---:|---:|
| `C_5` | 5 | 5 | 5 | 2 | 0.0000 | 2.236068 | 2.236068 |
| `C_7` | 7 | 7 | 7 | 3 | 0.0000 | 3.317667 | 3.317667 |
| `Cbar_7` | 7 | 7 | 7 | 2 | 0.0000 | 2.109916 | 2.109916 |
| `C_9` | 9 | 9 | 9 | 4 | 0.0000 | 4.360090 | 4.360090 |
| `Cbar_9` | 9 | 12 | 9 | 2 | 0.0000 | 2.064178 | 2.064178 |
| `Petersen` | 10 | 15 | 10 | 4 | 0.0000 | 4.000000 | 4.000000 |
| `Paley_13` | 13 | 26 | 13 | 3 | 0.0000 | 3.605551 | 3.605551 |
| `Kneser_7_2` | 21 | 105 | 21 | 6 | 0.0000 | 6.000000 | 6.000008 |
| `G_27` | 27 | 45 | 21 | 6 | 1.7321 | 9.000000 | infeas |

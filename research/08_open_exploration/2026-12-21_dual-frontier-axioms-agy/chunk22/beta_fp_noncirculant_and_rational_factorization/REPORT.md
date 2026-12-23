# Chunk 22 — `Beta-F29-DFT-And-NonCirculant-Rank8` Report

- **Date:** 2026-12-23
- **Runtime:** `8.470 s` (single-threaded, `< 35 MB` RAM)
- **`results.json` SHA-256:** `8693a5c353519f638eab153fb73b90f91c5abee70c512d5820efc1c522dfc158`

## 1. Part A — Exact `F_29` `7`th-Root-of-Unity (`ω = 7 mod 29`) DFT Sparsity

- **1D `C_7` control** (`841` asymmetric circulants): min rank = `5` (`21` hit rank 5).
- **1D `Cbar_7` control:** `0/21` rank-2 circulants; `35/35` rank-3 circulants (`3` symmetric, `32` asymmetric).
- **`C_7^2` (`49×49`) bidegree-(2,2) zero-set search:**
  - 2-orbit sweep (`841`): min rank `25`
  - Random 8-pt (`2000`, `1651` nonsingular): min rank `25`
  - Structured 8-pt (`500`, `245` nonsingular): min rank `25`
  - Best verified: rank `25` (`2orb_a4_b16`, `0` violations)
- **`Cbar_7^{*2}` (`49×49`) dual-code search:**
  - `3,000` random + `0` structured 8-subsets (`29` singular): rank `<= 8` found = `True`
  - Rank-9 `F_29` reconstruction verified: rank `9`, `0` violations
  - Real symmetric `L_1` relaxation: `||c||_1 = 49.000000`, `||c||_1/||c||_inf = 5.7543`, support size = `10`

## 2. Part B — Non-Circulant `U V^T` Alternating Rank-8 Completion (`Cbar_7^{*2}`)

| `p` | `r=9` control viols | `r=8` restarts × sweeps | `r=8` min violations | Hit 0? |
|---:|---:|---:|---:|:-:|
| 2 | 0 | 10 × 20 | 5 | N |
| 7 | 0 | 10 × 20 | 9 | N |
| 13 | 0 | 10 × 20 | 25 | N |

## 3. Verdict

- Any `C_7^2` matrix `< 16`: `False` (best = `25`)
- Any `Cbar_7^{*2}` matrix `<= 8`: `True`

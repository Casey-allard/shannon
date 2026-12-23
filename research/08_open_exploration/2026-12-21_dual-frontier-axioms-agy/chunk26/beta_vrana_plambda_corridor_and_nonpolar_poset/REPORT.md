# Chunk 26 — `Beta-Vrana-PLambda-Corridor-And-CSchur` Report

- **Date:** 2026-12-23
- **Runtime:** `2.322 s` (single-threaded, `< 35 MB` RAM)
- **`results.json` SHA-256:** `f7c86d6df9f1b6e24ab3be2c191011f45d58e258f64e8aaca7486f499b7ae0cf`

## 1. Part A — Exact 7th-Vertex `P_lambda` Anchors & Corridor (`101` pts)

| `lambda` | `H(P)` | `F_TH(C_7, P)` | `F_TH(Cbar_7, P)` | Duality slack |
|---|---:|---:|---:|---:|
| `0` | 2.584963 | 1.584962 | 1.000000 | -9.92e-11 |
| `1/7` | 2.807355 | 1.730169 | 1.077186 | 1.26e-11 |
| `1` | -0.000000 | 0.000000 | 0.000000 | 0.00e+00 |

- Duality slack across all `101` grid points: `min = -9.571e-09`, `max = 0.000000`
- `H_8` pushforward `max(F_TH(C_7, f0_* P) - F_TH(H_8, P)) = 0.041748` (monotone viol `0.00e+00`)

### Hypothetical Vrana Shift Corridor at `lambda = 1/7`

| `phi(C_7)` | `phi(Cbar_7)` polar min | `phi(Cbar_7)` W32 max | `Delta_7` (bits) | `Delta_{cb7}` min (bits) | `Delta_{cb7}` max (bits) |
|---:|---:|---:|---:|---:|---:|
| 3.26 | 2.147239 | 2.236068 | -0.025297 | 0.025297 | 0.083778 |
| 3.28 | 2.134146 | 2.236068 | -0.016473 | 0.016473 | 0.083778 |
| 3.30 | 2.121212 | 2.236068 | -0.007703 | 0.007703 | 0.083778 |
| 3.31 | 2.114804 | 2.236068 | -0.003338 | 0.003338 | 0.083778 |

## 2. Part B — Non-Polar W32.3 Box & `C_Schur` Lemma

- Non-polar W32.3 vertices: `[[3.2588407547461085, 2.1480030866207085], [3.2588407547461085, 2.23606797749979], [3.317667207394096, 2.109916264174742], [3.317667207394096, 2.23606797749979]]`
- `C_Schur` uniform values: `{'K_2': 1.9999999997542404, 'C_5': 4.999999973544978, 'C_7': 6.999999970186413}`

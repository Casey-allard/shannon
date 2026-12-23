# Chunk 19 — `Beta-NonTH-H8-Triangle-And-Char7-Audit` Report

- **Date:** 2026-12-23
- **Runtime:** `2.948 s` (single-threaded, `< 35 MB` RAM)
- **`results.json` SHA-256:** `626d236600271d7de97fec7606644a0ebaad84f36bc11ad0e4f9af7a5047cf7c`
- **Any char-7 breakthrough?** `False`

## 1. Part A — Non-`TH` `H_8`–`C_7`–`C̄_7` Base-Axiom `STAB°` Checks
- **Unique co-homomorphism `f: H̄_8 → C̄_7`:** `[0, 3, 1, 4, 6, 2, 2, 5]`
- **Exact product `α`:** `{'C_7^2': 10, 'C_7xCbar_7': 7, 'H_8xCbar_7': 6, 'H_8xHbar_8': 9, 'H_8^2': 10}`

| Target `φ` | `C_7^2` | `C_7 ⊠ C̄_7` | `H_8 ⊠ C̄_7` | `H_8 ⊠ H̄_8` | `H_8^2` | Binding |
|---|---:|---:|---:|---:|---:|---|
| `vartheta_C7` (3.3177) | 0.90852 | 1.00000 | 0.85714 | 0.90425 | 0.90852 | `C_7xCbar_7` |
| `vartheta_H8` (3.3017) | 0.91733 | 1.00000 | 0.85714 | 0.90862 | 0.91733 | `C_7xCbar_7` |
| `mid_3.28` (3.2800) | 0.92951 | 1.00000 | 0.85714 | 0.91463 | 0.92951 | `C_7xCbar_7` |
| `Theta_LB_C23` (3.2588) | 0.94162 | 1.00000 | 0.85714 | 0.92057 | 0.94162 | `C_7xCbar_7` |

## 2. Part B — Characteristic-`p` Circulant Minrank & `𝔽_7` Oblique Idempotents

| `p` | `C_5` asym | `C_7` asym | `C̄_7` sym | `C̄_7` asym | `C_7^2` `(I+aA_1+bA_2)` | `C̄_7^{*2}` `I+aA` | `G_27 rk(I+A)` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | 4 | 6 | 7 | 3 | 49 | 49 | 7 |
| 3 | 4 | 6 | 6 | 6 | 36 | 48 | 27 |
| 5 | 3 | 6 | 6 | 6 | 36 | 49 | 27 |
| 7 | 4 | 5 | 3 | 3 | 25 | 36 | 27 |
| 11 | 3 | 6 | 6 | — | — | — | 26 |

- **Exact `𝔽_7` oblique idempotents (`E^2 ≡ E mod 7`):** `C_7`: `1/49`, `C̄_7`: `1/2,401`.
- **Char-7 `7`-circulant diagnosis:** Over F_7, (x-1)^7 = x^7 - 1 makes every 7-circulant unipotent-Jordan with single eigenvalue s = sum(row) mod 7. Exact sweeps check whether char 7 unlocks non-trivial oblique idempotents or drops minrk(Cbar_7^{*2}) below vartheta(Cbar_7)^2 = 4.451747.

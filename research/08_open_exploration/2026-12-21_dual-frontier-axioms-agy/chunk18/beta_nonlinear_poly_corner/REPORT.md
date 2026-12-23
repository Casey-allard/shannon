# Chunk 18 — `Beta-Nonlinear-Poly-Corner-And-H8-Seam` Report

- **Date:** 2026-12-23
- **Runtime:** `0.279 s` (single-threaded, `< 50 MB` RAM, max `n = 27`)
- **`results.json` SHA-256:** `c6a41f8d11b80918477171d82c4f082625412a5b0dff9a42cf50b1aee0ff299a`
- **Any candidate passes all 3 gates?** `False`

## 1. Part A — 17-Graph Gate v8/v9 Poset & `H_8`–`C_7`–`C̄_7` Seam
- **Verified co-homomorphism edges (`n ≤ 13` + `K_2, K̄_2, K̄_3 ≤ G_27`):** `128`
- **`H_8` / `H̄_8`:** `ϑ(H_8) = 3.301694`, `ϑ(H̄_8) = 3.000000`, `ϑ(H_8)·ϑ(H̄_8) = 9.905083` (exact diagonal IS on `H_8 ⊠ H̄_8`: `8`).
- **Co-homomorphisms `f: H̄_8 → C̄_7` (mod `D_7`):** `1`
- **`F_ϑ(H_8, p*(H_8)) = 1.723207` bits** vs `max_f F_ϑ(C_7, f_*(p*(H_8))) = 1.730068` bits (gap to `log_2 ϑ(C_7)`: `0.000101` bits).

### Gate-v9 17-Var Log-Spectral Corridor Ranges

| Graph | Unconditional `[min, max]` | At `φ(C_7)=3.258841` | At `φ(C_7)=ϑ(H_8)=3.301694` |
|---|---|---|---|
| `C_7` | `[3.2588, 3.3177]` | `[3.2588, 3.2588]` | `[3.3017, 3.3017]` |
| `Cbar_7` | `[2.1099, 2.2361]` | `[2.1480, 2.2361]` | `[2.1201, 2.2361]` |
| `H_8` | `[3.1305, 3.3177]` | `[3.1305, 3.2588]` | `[3.1305, 3.3017]` |
| `Hbar_8` | `[3.0000, 3.0000]` | `[3.0000, 3.0000]` | `[3.0000, 3.0000]` |
| `H_1` | `[2.0000, 2.2361]` | `[2.0000, 2.2361]` | `[2.0000, 2.2361]` |
| `C_9` | `[4.0249, 4.5000]` | `[4.0249, 4.5000]` | `[4.0249, 4.5000]` |
| `C_13` | `[6.0000, 6.5000]` | `[6.0000, 6.5000]` | `[6.0000, 6.5000]` |
| `Pet` | `[4.0000, 5.0000]` | `[4.0000, 5.0000]` | `[4.0000, 5.0000]` |
| `Petbar` | `[2.2361, 2.5000]` | `[2.2361, 2.5000]` | `[2.2361, 2.5000]` |
| `G_27` | `[6.0000, 9.0000]` | `[6.0000, 9.0000]` | `[6.0000, 9.0000]` |

## 2. Part B — Non-Linear / Log-Convex Corner Interpolation
- **`C_{Mink,p}(STAB(Ḡ), TH(Ḡ))`:** any beats `ϑ(C_7)`? `False` (`Strictly above vartheta(C_7) for all p > 0 and lambda in [0, 1).`).

| `θ` | `TH×STAB°` `φ(C_5)` | `C_5^2` `I_5` sum (`>1`!) | `TH×H_{𝔽_2}` `φ(C_7)` | `TH×H_{𝔽_2}` `φ(G_27)` (`<9`!) |
|---:|---:|---:|---:|---:|
| 0.25 | 2.174559 | 1.057371 | 3.362340 | 8.451940 |
| 0.50 | 2.114743 | 1.118034 | 3.407614 | 7.937254 |
| 0.75 | 2.056571 | 1.182177 | 3.453498 | 7.453910 |

> **Reverse-Hölder Obstruction:** For any valid tensor-closed corner B with phi_B(C_7) >= vartheta(C_7), phi_{C_{geo,theta}(TH, B)}(C_7) = vartheta(C_7)^{1-theta} * phi_B(C_7)^theta >= vartheta(C_7). Thus log-convex interpolation with TH can beat vartheta(C_7) ONLY if B already beats vartheta(C_7).

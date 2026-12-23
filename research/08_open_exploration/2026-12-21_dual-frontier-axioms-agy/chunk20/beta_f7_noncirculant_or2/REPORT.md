# Chunk 20 — `Beta-F7-NonCirculant-OR2-And-G27-PrimeSpectrum` Report

- **Date:** 2026-12-23
- **Runtime:** `2.229 s` (single-threaded, `< 35 MB` RAM)
- **`results.json` SHA-256:** `9e6f472d392e444e65596ec6403a4d3cef1e85a14156390299e4acb9c1e07634`

## 1. Part A — Universal `minrk_𝔽(C_7) = 4` & `minrk_𝔽(C̄_7) = 3` (All Fields `𝔽`)
- Explicit rank-4 `C_7` and rank-3 `C̄_7` witnesses verified across `p ∈ {2, 3, 5, 7, 11, 13}`.
- **`𝔽_7` rank-3 symmetric circulants on `C̄_7`:** `[[1, 0, 4, 6, 6, 4, 0]]`.

## 2. Part B — Exact 3-Orbit Sweep & `M* ⊗ M*` Perturbations on `C̄_7^{*2}` (`49 × 49`)

| `p` | Triples `p^3` | `min rank` | Best `(a, b, c)` | `√min_rank` | `< ϑ(C̄_7)^2`? |
|---:|---:|---:|---|---:|---|
| 2 | 8 | 49 | `None` | 7.0000 | False |
| 3 | 27 | 36 | `[2, 0, 1]` | 6.0000 | False |
| 5 | 125 | 36 | `[1, 0, 1]` | 6.0000 | False |
| 7 | 343 | 25 | `[0, 2, 1]` | 5.0000 | False |

- **Kronecker square `M_{C̄_7}^* ⊗ M_{C̄_7}^*` (`[1, 0, 4, 6, 6, 4, 0]`):** exact rank **`9`** over `𝔽_7`, `0` non-edge violations on `C̄_7^{*2}`.
- **Fine-orbit perturbations (`168` tested):** min rank = **`9`** (`best = None`).

## 3. Part C — Prime Spectrum of `I + c A(G)` (`p ∈ {2, 3, 5, 7, 11, 13, 17, 19, 23}`)

> G_27 = SRG(27,10,1,5) has eigenvalues 10 (mult 1), 1 (mult 20), -5 (mult 6). For I + c G_27, eigenvalues are 1+10c (1), 1+c (20), 1-5c (6). At c=1, p=11: 1+10=11==0 mod 11 drops rank by 1 (to 26). At c=-1 (all primes p): 1+c=0 kills the 20-dim eigenspace, giving exact rank 7 for all p in {2..23} (and at c=1, p=2: I+G_27 == I-G_27 mod 2 gives rank 7).

| `p` | `G_27` `I+A` | `G_27` `I-A` | `G_27` `min_c` | `C_7` `min_c` | `C̄_7` `min_c` | `H_8` `min_c` | `H̄_8` `min_c` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | 7 | 7 | 7 | 7 | 7 | 7 | 7 |
| 3 | 27 | 7 | 7 | 6 | 6 | 7 | 7 |
| 5 | 27 | 7 | 7 | 6 | 6 | 6 | 7 |
| 7 | 27 | 7 | 7 | 5 | 5 | 7 | 7 |
| 11 | 26 | 7 | 7 | 6 | 6 | 7 | 7 |
| 13 | 27 | 7 | 7 | 5 | 4 | 7 | 7 |
| 17 | 27 | 7 | 7 | 6 | 6 | 7 | 7 |
| 19 | 27 | 7 | 7 | 6 | 6 | 7 | 7 |
| 23 | 27 | 7 | 7 | 6 | 6 | 7 | 7 |

- **Any `𝔽_7` `C̄_7^{*2}` below `9`?** `False`
- **Any `G_27` `min_c rank` below `7`?** `False`

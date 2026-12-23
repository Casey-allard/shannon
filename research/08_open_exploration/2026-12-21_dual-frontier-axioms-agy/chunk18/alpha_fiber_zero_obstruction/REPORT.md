# Chunk 18 — `Alpha-Fiber-Zero-Obstruction` Report

- **Date:** 2026-12-23
- **Runtime:** `9.608 s` (single-threaded, `< 50 MB` RAM)
- **`results.json` SHA-256:** `c9b513d9e993a045ba99bd33b6f338e47f691f2a1202b03767d78e290513d373`

## 1. Exact Theorem — Fixed-Radius Hamming-Fiber Deletion Preserves `Θ(C_7)`

> For any IS I subseteq C_7^{boxtimes d} and any fixed r >= 1, E_{H<=r}[I] has max degree Delta_r(d) <= sum_{j=1}^r C(d, j) * (alpha(C_7^j) - 1) = O_r(d^r) (for r = 1, exact Delta_1(d) <= 2d). Greedy MIS / Turan gives an H<=r-free subcode of size >= |I| / (Delta_r(d) + 1) = Omega_r(|I| / d^r), so lim_{d->inf} alpha(G_d^{(<=r)})^{1/d} == Theta(C_7) for ALL fixed r >= 1.

**Consequence:** Any genuine fiber-zero / minimum-Hamming-distance obstruction separating C_7^d from optimal capacity MUST operate at linear radius r(d) = Omega(d), NOT fixed r = O(1).

| `d` | `C_7^d` size | Turán floor `⌈M/(2d+1)⌉` | `M_free` (seed) | `G_d^{(1)}` LB | LB / `C_7^d` |
|---:|---:|---:|---:|---:|---:|
| 2 | 10 | 2 | 6 | 7 | 70.0% |
| 3 | 33 | 5 | 21 | 32 | 97.0% |
| 4 | 108 | 12 | 89 | 100 | 92.6% |
| 5 | 367 | 34 | 346 | 351 | 95.6% |
| 6 | 1118 | 86 | 759 | 759 | 67.9% |
| 7 | 3686 | 246 | 2755 | 2755 | 74.7% |

## 2. Part A — Exact Max `H=1`-Free Subcodes (`Δ_X[d] == 0`) from Staged `C_7^{2..7}` Codes

| Code | `d` | `M_orig` | `M_free` | Kept `%` | `max deg_{H=1}` (`≤2d`) | `rate_orig` | `rate_free` |
|---|---:|---:|---:|---:|---:|---:|---:|
| `C_7^2_opt_10` | 2 | 10 | 6 | 60.0% | 2 / 4 | 3.1623 | 2.4495 |
| `C_7^3_M33` | 3 | 33 | 21 | 63.6% | 1 / 6 | 3.2075 | 2.7589 |
| `C_7^4_M108` | 4 | 108 | 89 | 82.4% | 2 / 8 | 3.2237 | 3.0715 |
| `C_7^5_M367` | 5 | 367 | 346 | 94.3% | 1 / 10 | 3.2579 | 3.2197 |
| `C_7^6_M1118` | 6 | 1118 | 759 | 67.9% | 3 / 12 | 3.2216 | 3.0202 |
| `C_7^7_M3686` | 7 | 3686 | 2755 | 74.7% | 3 / 14 | 3.2323 | 3.1006 |

## 3. Part B & C — Small-`d` Proofs & Single-Threaded ILS on `G_3^{(1)}, G_4^{(1)}, G_5^{(1)}`
- **Exact `α(G_2^{(1)}) = 7`** (rate `2.645751` vs `α(C_7^2)=10`).
- **Exact `α(G_3^{(≤2)}) = 7`** (pigeonhole UB `7` = witness `{(t, 2t, 3t) mod 7}`).
- **`G_3^{(1)}` sandwich:** **`32 ≤ α(G_3^{(1)}) ≤ 33`** (rate `3.174802`, `0.254 s`).
- **`G_4^{(1)}` ILS LB:** **`100`** (rate `3.162278`, `0.321 s`).
- **`G_5^{(1)}` ILS LB:** **`351`** (rate `3.228951`, `rate - Θ_LB = -0.029890`, `1.36 s`).

## 4. Part D — Exact `C_5^4` `[4, 2, 3]_5` MDS Control
- Out of `625` linear `[4, 2]_5` codes: **`88`** valid `C_5^4` ISs of size 25, **`88`** `H=1`-free (`d_H ≥ 2`), **`0`** `[4, 2, 3]_5` MDS (`d_H ≥ 3`).

| `C_5` code | `M` | `min d_H` | `deg_{H=1}` | `deg_{H=2}` |
|---|---:|---:|---:|---:|
| `C_5^2_lin` | 5 | 2 | 0.0000 | 4.0000 |
| `C_5^4_lin` | 25 | 2 | 0.0000 | 8.0000 |
| `C_5^4_quad_kf` | 25 | 2 | 0.0000 | 4.8000 |
| `C_5^4_cubic_kf` | 25 | 2 | 0.0000 | 4.0000 |
| `C_5^4_asym_kf` | 25 | 2 | 0.0000 | 6.7200 |

# Chunk 26 — `Alpha-Galois-Closure-And-d4-Q4-Zero` Report

- **Date:** 2026-12-23
- **Runtime:** `21.603 s` (single-threaded, `< 35 MB` RAM)
- **`results.json` SHA-256:** `788f348db5d8c17d79708c10349a3b4ead7b97cae736ad2b851e7b7893aae4b0`

## 1. Part A — Galois-Closure Parseval Split (`C_7^{2..7}`)

| Code | `d` | `B_0 \ {0}` | Galois shadow | `S_3(d)` escaped |
|---|---:|---:|---:|---:|
| `C_7^2_opt_10` | 2 | 0.08475 | 0.91525 | 0.00000 |
| `C_7^3_M33` | 3 | 0.07434 | 0.83710 | 0.08856 |
| `C_7^4_M108` | 4 | 0.06929 | 0.50006 | 0.43065 |
| `C_7^5_M367` | 5 | 0.05993 | 0.32768 | 0.61239 |
| `C_7^6_M1118` | 6 | 0.04590 | 0.28069 | 0.67341 |
| `C_7^7_M3686` | 7 | 0.02046 | 0.21008 | 0.76946 |

### Algebraic-Integer Norm `N(xi) = |F(xi)|^2 |F(2xi)|^2 |F(3xi)|^2 in Z_{>=0}`

| Code | `max rel int err` | `B_0` `N=0` / total | `min nz |F(xi)|^2` | conjugates & `N` |
|---|---:|---:|---:|---|
| `C_7^2_opt_10` | 1.01e-15 | 0/24 | 0.307979 | `[0.30797852836990414, 0.6431041321077903, 5.048917339522304, 1]` |
| `C_7^3_M33` | 2.76e-14 | 0/124 | 0.012082 | `[0.012081585130131424, 6.780167471650518, 12.207750943219345, 1]` |
| `C_7^4_M108` | 2.89e-14 | 0/624 | 0.018786 | `[0.018786359046604684, 1.3428953210574845, 39.6383183198959, 1]` |

## 2. Part B — Exact `HiGHS` Binary MILP (`B_0`-Free `{0,1}` Subsets)

- `Z_7^2` non-empty `B_0`-free subset infeasible: `True` (`The problem is infeasible. (HiGHS Status 8: model_status is Infeasible; primal_status is None)`)
- `Z_7^3` linear `S={x1+2x2+3x3==0}`: size `49`, `max|F[B0]| = 1.67e-15`, `Q_3 = 7.98e-33`
- `C_7^3` non-empty `B_0`-free **independent set** feasible: `False` (`The problem is infeasible. (HiGHS Status 8: model_status is Infeasible; primal_status is None)`)

## 3. Part C — Matrix-Free `rfftn` `d = 4` (`C_7^4`, `2,401` verts)

- `max Phi_box(Q_4 = 0)`: `0.060334` (`Q_4 = 1.3931154496520316e-14`)
- `max Phi_both(Q_4 = 0)`: `0.060196`

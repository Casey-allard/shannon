# Chunk 27 — `Alpha-Galois-Unit-AMGM-And-d5-Q5-Zero` Report

- **Date:** 2026-12-23
- **Runtime:** `7.853 s` (single-threaded, `< 35 MB` RAM)
- **`results.json` SHA-256:** `eb8974c97a96292ca3d581f6903cae0bed9fc56d9385351ff92290c279471d39`

## 1. Part A — Exact Galois Orbits, `N(O)` Histograms & Lovász Defect (`d = 2..5`)

| Code | `d` | `max rel int err` | Lovász defect rel err | Type-1 (`N=0, 1, 2..10, >10`) | Type-2 (`N=0, 1, 2..10, >10`) |
|---|---:|---:|---:|---|---|
| `C_7^2_opt_10` | 2 | 1.01e-15 | 2.69e-15 | `(0, 0, 0, 4)` | `(0, 3, 0, 1)` |
| `C_7^3_M33` | 3 | 2.76e-14 | 4.80e-15 | `(0, 12, 0, 24)` | `(0, 6, 0, 7)` |
| `C_7^4_M108` | 4 | 2.98e-14 | 3.75e-15 | `(0, 4, 3, 225)` | `(0, 7, 2, 31)` |
| `C_7^5_M367` | 5 | 3.13e-14 | 7.16e-15 | `(0, 4, 5, 1311)` | `(0, 1, 2, 118)` |

### Analytic AM–GM + Lovász Coupling Floor (`N >= 1`) & Empirical `E[N(O)^{1/3}]`

| Code | Type-1 `N>=1` shadow ratio | Joint `N>=1` shadow ratio | Type-1 `N>=1` blind ratio | Emp Type-1 `E[N^{1/3}]` | Emp Type-2 `E[N^{1/3}]` |
|---|---:|---:|---:|---:|---:|
| `C_7^2_opt_10` | 0.077020 | 0.274673 | 0.072604 | 5.0129 | 1.5181 |
| `C_7^3_M33` | 0.032443 | 0.065974 | 0.028816 | 10.5749 | 4.7144 |
| `C_7^4_M108` | 0.013335 | 0.019353 | 0.008401 | 30.9727 | 9.9734 |
| `C_7^5_M367` | 0.004987 | 0.006257 | 0.002370 | 81.7450 | 39.3717 |

- Closed-form `s0+s1+s2 = 5.485375` vs `7*theta_LB = 22.811885` (base ratio `0.240461` per dim; requires `E[N^0.3333333333333333]` growth base `>= 4.1587` to stay `O(1)`).

## 2. Part B — Matrix-Free `rfftn` `d = 5` (`C_7^5`, `16,807` verts, `13,682` real vars)

- Reference `c = (vartheta/7)^5 = 0.023915`
- Finite-diff grad max rel err: `{'box': 2.5534402023352776e-10, 'both': 2.5534402023352776e-10}`
- `max Phi_box(Q_5 = 0)`: `0.025938` (`Q_5 = 5.353881277434654e-15`)
- `max Phi_both(Q_5 = 0)`: `0.026027`

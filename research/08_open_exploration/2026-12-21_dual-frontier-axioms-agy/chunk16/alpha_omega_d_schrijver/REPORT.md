# Chunk 16 — `Alpha-Omega-D-Averaged-Schrijver-C7` Report

- **Date:** 2026-12-23
- **Directory:** `research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk16/alpha_omega_d_schrijver/`
- **Execution Mode:** Single-threaded, lightweight (`< 50 MB` RAM). Dense `2,401 × 2,401` `C_7^4` Part B was intentionally omitted for host memory safety; **Part A (`406/406` complete `C_7^3` `k=3` atlas)** and **Part C (`16/16` linear & nonlinear keyed-flat `C_5^4` `k=3,4` controls)** are 100% complete and retained with full raw witnesses.

## 1. Part A — Complete `k = 3` Orbit Atlas & Optimal-Face Fixed Point on `C_7^3`

- Exact `Aut(C_7^3)` (`|Aut| = 16,464`) enumeration: **`406 / 406`** canonical 3-IS orbits (`5,242,755` unordered 3-ISs, `31,456,530` labeled 3-ISs; `406` raw witness JSONs in `witnesses_c7_d3_k3/`).
- `ϑ'(H_{u,v})` distribution across all `406` orbits: `min = 32.071513`, `median = 32.674352`, `max = 32.878082`; uniform 3-IS average `3 + E[ϑ'] = 35.651103` (`-2.3720%`).
- `ϑ(H_{u,v})` distribution across all `406` orbits: `min = 32.179445`, `median = 32.782334`, `max = 33.046197`.
- **Exact Fourier optimal-face LP bounds (`ϑ(C_7)^3 = 36.517283`):**
  - Unconstrained (`3 + max ϑ'_UB`): `35.878082` (`-0.639201`, **`-1.7504%`**)
  - Lovász / Schrijver PSD optimal face at `M = ϑ^3`: `35.801423` (`-0.715860`, **`-1.9603%`**)
  - **Exact fixed point `M*^{(3)}(3)`:** **`35.804357`** (`[35.804356555502, 35.804356555563]`, **`-0.712927`**, **`-1.9523%`**; `p*(has 0) = 34.02%`, `p*(full) = 23.64%`).

## 2. Diagonal `(d, k)` Scaling Table (`k = 2, 3` vs `d = 2, 3`)

| `d` | `k` | `ϑ(C_7)^d` | `M*^{(k)}(d)` | `Δ = M* - ϑ^d` | Rel. gap `%` | Extra-anchor ratio `Δ_3/Δ_2` |
|---:|---:|---:|---:|---:|---:|---:|
| 2 | 2 | `11.006916` | `10.304820` | `-0.702096` | `-6.3787%` | — |
| 2 | 3 | `11.006916` | `10.178399` | `-0.828517` | `-7.5272%` | `1.180×` |
| 3 | 2 | `36.517283` | `36.014099` | `-0.503184` | `-1.3779%` | — |
| **3** | **3** | **`36.517283`** | **`35.804357`** | **`-0.712927`** | **`-1.9523%`** | **`1.417×`** |

**Asymptotic observation:** Moving from `k = 2` to `k = 3` boosts `Δ_3/Δ_2` from `1.180×` (`d=2`) to `1.417×` (`d=3`), yet even along the diagonal `k = d` the relative gap drops sharply from **`-6.38%`** (`d=2, k=2`) to **`-1.95%`** (`d=3, k=3`, `3.27×` smaller).

## 3. Part C — Mandatory Linear & Nonlinear Keyed-Flat `C_5^4` Controls

- **`16 / 16` cases certified exact zero null (`all_null_certified = true`)** across `k = 3, 4` subsets of both linear `C_5^4` and `c5_nonlinear_keyed_flat_4d()`.
- `max_abs_warmstart_diff = 4.192202e-13`, `max_abs_drop_vs_exact = 4.192202e-13`.

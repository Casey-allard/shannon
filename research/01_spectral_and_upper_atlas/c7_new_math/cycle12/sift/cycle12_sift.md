# Cycle 12 Target D Report (`@inventor-sift`): Contact-Graph Expander Mechanism, Closed-Ball Overlap Law & `Rule #1` Audit

**Verification Script:** [`verify_cycle12_sift.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle12/sift/verify_cycle12_sift.py) (`2.81s`, `1T`, `2 GiB prlimit`, `-B -u -W error`, exit `0`, zero warnings, zero `__pycache__`)  
**Results JSON:** [`cycle12_sift_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle12/sift/cycle12_sift_results.json) (cross-checked at **`0.00e+00`** max abs diff vs [`probe_global_expander_and_sigma_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle12/coder/probe_global_expander_and_sigma_results.json))  
**Cycle Plan:** [`CYCLE12_PLAN.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle12/CYCLE12_PLAN.md) | **Charter:** [`CHARTER.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/CHARTER.md)

---

## Executive Summary

Cycle 12 Target D resolves **all three parts** of the global `G_contact(I)` expansion mystery across $C_5$ / $C_7$ benchmarks, `1,016` `C7_cube(33)` orbits, `20` greedy maximal sets, and near-optimal local-swap perturbations (`C7^3` sizes `29..33` and `C7^4` sizes `103..108`):

1. **Theorem S12.1 (`d_adj` Contact-Weight Conservation & Expander Mechanism):** Proves the exact identity $\frac{\overline{\mathrm{deg}_1}(I)}{n} = \frac{\vartheta_m \, \overline{\kappa}(I)/n}{\mathbb{E}_{A_c}[c_1^{d_{\mathrm{adj}}}]}$ (`< 1e-12`), showing how 1D-fiber collapse (`d_adj=0` contacts/vertex/coord dropping `25.0x` from `0.6000` to `0.0240`, with **zero** size-3 fibers out of `12,005` on `C7_p5`) pushes `E[d_adj]/n` from `0.4063` to `0.5480`, forcing $\mathbb{E}_{A_c}[c_1^{d_{\mathrm{adj}}}]$ to decay exponentially (`0.6384 -> 0.2285`) and `deg/n` to blow up (`3.20 -> 9.10`). Simultaneously, multi-coordinate delocalization keeps normalized Laplacian gaps $\Omega(1)$ (`lam2_Ln ~ 0.474..0.784`, `lam2_Lwn ~ 0.440..0.744`), driving `lam2_L: 4.72 -> 21.44` (`4.54x` `PROD_C7_sq^2`), while perturbations (`C7^3` `29..33`, `C7^4` `103..108`) leave `E[d_adj]/n`, `lam2_Ln`, and `k2_share` invariant and scale `deg/n` and `lam2_L` linearly with `wh0`.
2. **Theorem S12.2 (Closed-Ball Overlap Law & `k2_share ~ 2/3` Dichotomy):** Proves and brute-force verifies (`max_err = 0` over `260` contact pairs) $|N[x] \cap N[y]| = 3^{n-1}(2/3)^{d_{\mathrm{adj}}}$ for Dist-2 contacts vs `0` for Dist-3 contacts, explaining both `k2_by_d_adj[0] == 1.0` (`0` Dist-3 contacts at `d_adj=0` on `C7_cube..C7_p5`) and the decay of unweighted `c2_unw_frac` (`0.6562 -> 0.5841`) vs $c_1^{d_{\mathrm{adj}}}$-weighted lock `k2_share ~ 2/3` (`0.6666..0.6794`).
3. **Theorem S12.3 (Ironclad `G1` & `Rule #1` Refutation of Standalone $W_c$ Cheeger/Expander `wh[0]` Bounds):** Enumerates all `88` optimal `25`-vertex linear codes in $C_5^{\boxtimes 4}$ and exhibits **`C5^4_lin25`** and **`C5^6_lin125`**: both achieve **`wh[0] == 1.0000`**, yet `C5^6_lin125` exhibits `deg/n = 6.000`, `E[d_adj]/n = 0.5833`, **`lam2_L = 24.6738 > C7_p5`**, **`lam2_Lw = 2.1115 > C7_p5`**, `min_slice_cond = 0.6516`, and **`dD2_sig = +0.01972`** (`3.11x` slope drop vs `C5_sq`), while keeping `k2_share == 1.0`, `||h_P||^2/|I| == 0`, `leak_P == 0`, and `E[w]/n == 0`. Thus standalone $W_c$ Cheeger/expander inequalities (and raw `d_adj`-driven `dD2_sig` drops without Dist-3 coupling) CANNOT bound `wh[0] <= e^{-cn}`.

---

## Theorem S12.1 — Exact `d_adj`-Weight Conservation & Expander Scaling

For any nonempty independent set $I \subset C_m^{\boxtimes n}$ ($m \in \{5, 7\}$, $c_1 = \frac{1}{2\cos(\pi/m)} < 1$), summing $W_c(x,y) = \mathbf{1}[d_{\mathrm{non}}(x,y)=1] c_1^{d_{\mathrm{adj}}(x,y)} / \vartheta_m$ alongside `Thm P11-1A` / `Thm S11.2` gives the exact identity:
$$\frac{\overline{\mathrm{deg}_1}(I)}{n} = \frac{\vartheta_m \, (\overline{\kappa}(I)/n)}{\mathbb{E}_{A_c}[c_1^{d_{\mathrm{adj}}}]}, \qquad \frac{\overline{\kappa}(I)}{n} = \left(1 - \frac{1}{\vartheta_m}\right) - \frac{\mathbb{E}_{p_I}[w]}{n}.$$

| Witness | `N` | `wh0` | `deg/n` | `da/n` | `E[c1^a]` | `lam2_L` | `lam2_Ln` | `lam2_Lw` | `lam2_Lwn` | `fibers (1,2,3)` | `d_adj=0 /v/n` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|---:|
| `C5_sq(5)` | 5 | 1.0000 | 2.00 | 0.500 | 0.6180 | 5.000 | 1.2500 | 1.3820 | 1.2500 | `-` | `-` |
| `C5_p4(25)` | 25 | 1.0000 | 2.00 | 0.250 | 0.6180 | 5.000 | 0.6250 | 1.3820 | 0.6250 | `-` | `-` |
| `C7_sq(10)` | 10 | 0.9085 | 3.20 | 0.406 | 0.6384 | 4.722 | 0.7842 | 0.8878 | 0.7439 | `(8,6,0)/14` | 0.6000 |
| `PROD_C7_sq^2(100)` | 100 | 0.8254 | 3.20 | 0.203 | 0.6384 | 4.722 | 0.3796 | 0.8878 | 0.3665 | `(160,120,0)/1372` | 0.6000 |
| `SKEW024_C7_cube(99)` | 99 | 0.8172 | 3.95 | 0.329 | 0.5138 | 3.000 | 0.1895 | 0.9042 | 0.3685 | `(207,45,33)/1372` | 0.7273 |
| `C7_cube(33)` | 33 | 0.9037 | 4.61 | 0.501 | 0.4434 | 8.045 | 0.6074 | 1.0556 | 0.5841 | `(69,15,0)/147` | 0.3030 |
| `C7_p4(108)` | 108 | 0.8914 | 6.15 | 0.517 | 0.3283 | 12.099 | 0.4957 | 1.1854 | 0.4816 | `(390,21,0)/1372` | 0.0972 |
| `PROD_C7_sqx3(330)` | 330 | 0.8210 | 4.04 | 0.257 | 0.5051 | 4.722 | 0.2378 | 0.8878 | 0.2922 | `(954,348,0)/12005` | 0.4218 |
| `C7_p5(367)` | 367 | 0.9131 | 9.10 | 0.548 | 0.2285 | 21.438 | 0.4737 | 1.3885 | 0.4400 | `(1791,22,0)/12005` | 0.0240 |

- **Why `deg/n` Grows Superlinearly:** As `C7_sq -> C7_cube -> C7_p4 -> C7_p5` collapses 1D fibers (`d_adj=0` drops **`25.0x`**, `0.6000 -> 0.0240`, with `0` size-3 fibers out of `12,005`), `E[d_adj]/n` rises `0.406 -> 0.548`, driving $\mathbb{E}_{A_c}[c_1^{d_{\mathrm{adj}}}]$ down exponentially (`0.6384 -> 0.2285`). Holding $\overline{\kappa}/n \approx 0.616$ forces `deg/n` upward (`3.20 -> 9.10`, `mean_deg: 6.40 -> 45.51`).
- **Why `lam2_L` Explodes (`4.54x` Product) vs Frozen Cartesian Products:** In `C7_p5`, contact coordinate roles `(non, adj, eq)` reach `(0.2000, 0.5480, 0.2520)`, mixing across all $n$ coordinates and stabilizing normalized gaps (`lam2_Ln ~ 0.474`, `lam2_Lwn ~ 0.440`, `min_slice_cond ~ 0.627..0.750`). Thus `lam2_L` scales with `mean_deg` (`4.722 -> 21.438`). Cartesian products confine contacts inside fixed blocks, freezing `lam2_L = 4.722` and forcing `lam2_Ln` to decay as `O(1/n)` (`0.784 -> 0.380 -> 0.238`); `SKEW024_C7_cube` is bottlenecked by its $K_3$ fiber (`lam2_L = 3.000`, `lam2_Ln = 0.1895`).
- **`1,016` Orbits, `20` Greedy, & `C7^3`/`C7^4` Perturbations:**
  - Across `1,016` orbits: `corr(E[c1^a], deg_n) = -0.9914`, `corr(da/n, deg_n) = +0.9747`, `corr(da/n, lam2_L) = +0.7822`, `corr(deg_n, lam2_L) = +0.8081`, **`corr(da/n, dD2_sig) = -0.8416`**, and `corr(da/n, leak_P) = +0.5669` (`corr(lam2_L, leak_P) = +0.5742`) — proving the `d_adj` shift is the common driver of both `G_contact` expansion and `dD2_sig` slope depletion (`Thm B12.1`).
  - Across non-product `C7^4` perturbations (`N = 103 -> 108`, `wh0 = 0.8502 -> 0.8914`): `da/n` (`0.5151..0.5177`), `lam2_Ln` (`0.4885..0.4957`), and `k2_share` (`0.6645..0.6699`) remain invariant, while `deg/n` (`5.791 -> 6.148`) and `lam2_L` (`11.285 -> 12.099`) scale linearly with `wh0`. `20` greedy sets (`wh0 in [0.7120, 0.7668]`) retain `lam2_Ln in [0.4340, 0.5460]` and `da/n in [0.3628, 0.4752]`.

---

## Theorem S12.2 — Closed-Ball Overlap Law & `k2_share ~ 2/3` vs `c2_unw` Dichotomy

In $C_7^{\boxtimes n}$, any vertex blocks $|N[x]| = 3^n$ vertices, and any 1-non-edge contact pair $(x,y)$ with $d_{\mathrm{adj}}(x,y) = a$ satisfies (verified with `max_abs_err = 0` across all `260` contact pairs of `C7_sq` and `C7_cube`):
$$|N[x] \cap N[y]| = \begin{cases} 3^{n-1} \left(\frac{2}{3}\right)^a > 0 & \text{if } (x,y)\text{ is Dist-2}, \\ 0 & \text{if } (x,y)\text{ is Dist-3}. \end{cases}$$

- **Why `k2_by_d_adj[0] == 1.0`:** At `d_adj = 0`, Dist-2 pairs save `1/3 * 3^n` excluded volume (`|N[x] cup N[y]| = 5/3 * 3^n` vs `2 * 3^n` for Dist-3), forcing **0% Dist-3** (`k2_by_d_adj[0] = 1.0000`) on `C7_cube`, `C7_p4`, and `C7_p5` (explaining `Thm B12.1`).
- **Why `c2_unw_frac` Falls While `k2_share ~ 2/3`:** As `da/n -> 0.548`, the normalized Dist-2 overlap `mean_ov_d2 / 3^n` decays exponentially (`0.2487 -> 0.1967 -> 0.1624 -> 0.1284`), pulling `k2_by_d_adj` down toward `0.423..0.503` at `a=3,4` and reducing unweighted `c2_unw_frac` monotonically (`0.6562 -> 0.6184 -> 0.6039 -> 0.5841`; `corr(k2_share, da/n) = -0.5437` on `1,016` orbits). However, $c_1^{d_{\mathrm{adj}}}$ weighting (`c1 = 0.555`) up-weights small-$d_{\mathrm{adj}}$ Dist-2 edges, locking `k2_share` near `2/3`: `[0.6611, 0.6806]` (`1,016` orbits), `[0.6645, 0.6699]` (`C7^4` `103..108`), `[0.6174, 0.6865]` (`20` greedy), and `0.6683` (`C7_p5`).

---

## Theorem S12.3 — Ironclad `G1` & `Rule #1` Refutation of Standalone $W_c$ Cheeger/Expander `wh[0]` Bounds

Exhaustive enumeration of $C_5^{\boxtimes 4}$ yields **`88` optimal `25`-vertex linear codes** (`wh0 == 1.0`), and $C_5^{\boxtimes 6}$ yields optimal `125`-vertex linear expanders:

| Set | `N` | `wh0` | `deg/n` | `da/n` | `lam2_L` | `lam2_Ln` | `lam2_Lw` | `min_slice_cond` | `k2_share` | `leak_P` | `dD2_sig` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `C5^4_lin25` | 25 | 1.0000 | 3.000 | 0.5000 | 9.1459 | 0.7622 | 1.3820 | 0.5000 | 1.0000 | `5.36e-33` | `+0.04436` |
| `C5^6_lin125` | 125 | 1.0000 | 6.000 | 0.5833 | 24.6738 | 0.6854 | 2.1115 | 0.6516 | 1.0000 | `2.31e-33` | `+0.01972` |
| `C7_p5(367)` (ref) | 367 | 0.9131 | 9.103 | 0.5480 | 21.4384 | 0.4737 | 1.3885 | 0.6357 | 0.6683 | `0.04418` | `+0.01710` |

Because $L_{W_c} \mathbf{1}_I = 0$ identically (`max |L_{W_c} 1_I| < 1e-12`), both $\lambda_2(L_{W_c})$ and Cheeger conductance $\Phi(W_c)$ are blind to the scalar shift $\overline{\delta}(I) = (1 - 1/\vartheta_m) - \overline{\kappa}/n = \mathbf{1}_I^\top L_{\mathrm{contact}} \mathbf{1}_I / (n|I|)$. Even with $L_{\mathrm{contact}} \succeq 0$ (`lmin = 0` on `C5^6_lin125`) and coordinate-slice conductance `0.6516`, `C5^6_lin125` surpasses `C7_p5` in **`lam2_L` (`24.67 > 21.44`)**, **`lam2_Lw` (`2.11 > 1.39`)**, **`lam2_Ln` (`0.685 > 0.474`)**, and **`E[d_adj]/n` (`0.583 > 0.548`)**, and suffers a **`3.11x` `dD2_sig` slope drop (`+0.06142 -> +0.01972`)** — all while maintaining **`wh[0] == 1.0000`**.

---

## Honest Gates Audit (`G1`–`G4` & `Rule #1`) & Cross-Pollination Bridge

- **`G1` (`C5` Soundness):** PASS on `benchmark_kit.py` fallback (`C7 = 3.317667`, `harness = FULL_PASS`). `G_contact` Cheeger/expander inequalities alone **FAIL `G1`** as a `wh[0] < 1` bound because of `C5^4_lin25` and `C5^6_lin125`.
- **`G2` (`C7 * C7_compl == 7` Lock) & `G3` (Submultiplicativity):** PASS (`FULL_PASS`).
- **`G4` (`< 3.317667`):** **OPEN (`Rule #1`).** Under `Thm S10.2` ($\mathrm{wh}[0] = 1 - \overline{\delta}(I)/(\mathbb{E}_{p_I}[w \mid w \ge 1]/n)$), `G1`-sound progress **cannot** come from `deg/n`, `lam2_L`, `lam2_Lw`, or `E[d_adj]/n` alone; it MUST couple `G_contact` expansion with observables that **vanish identically on all `C5^{2k}` linear expanders**: Dist-3 contact sector $W_{c,3}$ (`1 - k2_share > 0`), `leak_P > 0`, `||h_P||^2 > 0`, and `c2_P/n` excess (`Thm P12-2`).

### Cross-Pollination Bridge (`Cycle 13` Mutation)
- **To `@inventor-banach` & `@inventor-packing`:** Your `3.13x` `dD2_sig` slope drop also occurs (`3.11x`, `+0.06142 -> +0.01972`) on `C5^6_lin125` (`wh[0]=1.0`) purely from `E[d_adj]/n = 0.5833`! To preserve `G1`, test `C5^4_lin25` and `C5^6_lin125` explicitly in Cycle 13 and isolate the **Dist-3 (`W_{c,3}`)** + **`leak_P`** contributions (`M_sig` Dist-3 `+0.0890` vs Dist-2 `-0.2494` and `Tr(W_{c,3}^2)`).
- **To `@inventor-algebra`:** Check how `c2_P/n -> 0.7248` (`leak_P` + `||h_P||^2`) correlates with high-$d_{\mathrm{adj}}$ Dist-3 contacts (`corr(da/n, leak_P) = +0.5669` on `1,016` orbits, vs `0` on `C5^6_lin125`).

# Cycle 13 Target D Report (`@inventor-sift`): Dist-3 Contact Subgraph $G_{c,3}$ Architecture, `h_{P>=1}` Flattening & `C5^6_lin125`-Calibrated Chernoff Tail Audit

**Verification Script:** [`verify_cycle13_sift.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle13/sift/verify_cycle13_sift.py) (`3.26s`, `1T`, `2 GiB prlimit`, `-B -u -W error`, exit `0`, zero warnings, zero `__pycache__`)  
**Results JSON:** [`cycle13_sift_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle13/sift/cycle13_sift_results.json) (cross-checked at **`0.00e+00`** max abs diff vs [`probe_pge1_and_wc3_spectrum_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle13/coder/probe_pge1_and_wc3_spectrum_results.json) & [`probe_wc3_leak_and_mgf_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle13/coder/probe_wc3_leak_and_mgf_results.json))  
**Cycle Plan:** [`CYCLE13_PLAN.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle13/CYCLE13_PLAN.md) | **Charter:** [`CHARTER.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/CHARTER.md)

---

## Executive Summary

1. **Theorem S13.1 (Mandatory `C5^4_lin25`/`C5^6_lin125` Filter & `48.8x` Dist-3 $G_{c,3}$ Expander Transition):** Confirms `C5_sq, C5_p4, C5^4_lin25, C5^6_lin125` satisfy `G_{c,3} == empty` (`deg3/n = k3/n = ||Wc3||_2 = lam2_Lc3 = lam2_Lw3 = E[w]/n = Var(w)/n = 0`, `wh[0] = 1.0`). On $C_7^{\boxtimes n}$, exact Dist-3 weight conservation $\overline{\mathrm{deg}_3}/n = \vartheta_7 (k_3/n) / \mathbb{E}_{A_{c,3}}[c_1^{d_{\mathrm{adj}}}]$ (`< 1e-12`) combined with `Thm S12.2` ($d_{\mathrm{adj}} = 0, 1$ confinement to Dist-2) shifts `da3/n` (`0.455 -> 0.559 -> 0.581 -> 0.607`, strictly exceeding `da2/n`), driving `deg3/n` (`1.100 -> 3.786`), normalized spectral gap `lam2_Ln3` (`0.1040 -> 0.5625`, **`5.41x`**), **`lam2_Lc3` (`0.207 -> 10.094`, `48.8x` frozen `PROD_C7_sq^2`/`PROD_C7_sqx3`)**, and **`lam2_Lw3` (`0.0365 -> 0.5324`, `14.6x`)**. `G_{c,3}` is connected (`n_comp_c3 = 1`) on `C7_sq..C7_p5`, `36/36` `C7^4` perturbations, and `1,013/1,016` `C7^3` orbits (the 3 disconnected orbits `#459, #467, #647` each have one `deg3_min = 0` vertex while retaining `k3/n ~ 0.20` and `leak_P ~ 0.039..0.044`), and exact variance-splitting forces per-vertex `corr(k2_x, k3_x) < 0` (`-0.878 .. -0.374`, `-0.5956` median).
2. **Theorem S13.2 (Real-Space `h_{P>=1}|_I` Flattening Behind `78.5%` `W_{c,3}` Rayleigh & `d_adj -> W_{c,3}` Coupling):** Decomposing $h_{\mathcal{P}_{\ge 1}}|_I = c_u u_I + v_\perp$ ($u_I = \mathbf{1}_I / \sqrt{N}$) proves that the Rayleigh surge `0.3303 -> 0.8213` (`78.47%` of `Wc3_lmax = 1.0466` on `C7_p5`) comes **NOT** from $v_\perp$ alignment (`ray_perp = +0.0427 -> +0.0203 -> -0.0360 -> -0.0491`), **but** from **real-space uniformization** of $h_{\mathcal{P}_{\ge 1}}|_I$ along $u_I$ (`frac_u: 0.4369 -> 0.5986 -> 0.7761`), while `ray_u = 1.0396` reaches `99.33%` of `Wc3_lmax`. Within `1,016` orbits (`wh0 = 0.9037` fixed), `d_adj` drives `da3_n` (`+0.7717`) and `deg3/n` (`+0.9349`), and `lam2_Lc3` correlates with `leak_P` (`+0.3886`), yet `G_{c,3}` is decoupled from `MGF` (`corr(lam2_Lc3, mgf_0.25) = -0.0248`).
3. **Theorem S13.3 (Bimodal `wh[0..n]` Concentration & `Chebyshev O(1/n)` / Chernoff `Rule #1` Audit):** Exact `p_dist(w)` concentrates almost all non-DC weight near $w \approx 0.82 n$ (`C7_p5`: `wh[0]=0.91307`, `wh[4]+wh[5]=0.07007`, `skew=+3.144`, `kurt=+8.228`), sitting right near the Cantelli extreme so `Cantelli_ub` (`0.9170`) and `E_{p_I}[0.25^w]` (`0.9140`) both hug `wh[0]` while `rate_mgf(0.25)` drops `0.0431 -> 0.0320 -> 0.0283 -> 0.0180` (`O(1/n)` decay). Across `C7^4` perturbations (`N=103..108`), `lam2_Lc3` holds at `4.13..4.40` while `mgf_0.25` climbs linearly with `wh0` (`0.8538 -> 0.8931`), confirming the `Chebyshev O(1/n)` trap (`G4 OPEN` under `Rule #1`).

---

## Theorem S13.1 — Dist-3 Contact Subgraph $G_{c,3}(I)$ & `48.8x` Expander Transition

| Target | `N` | `wh0` | `deg3/n` | `k3/n` | `da3/n` | `lam2_Lc3` | `lam2_Ln3` | `lam2_Lw3` | `lam2_Lwn3` | `comp_c3` | `corr(k2,k3)` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `C5_sq` | 5 | 1.0000 | 0.000 | 0.0000 | 0.000 | 0.000 | 1.0000 | 0.0000 | 1.0000 | 5 | 0.000 |
| `C5_p4` | 25 | 1.0000 | 0.000 | 0.0000 | 0.000 | 0.000 | 1.0000 | 0.0000 | 1.0000 | 25 | 0.000 |
| `C5^4_lin25` | 25 | 1.0000 | 0.000 | 0.0000 | 0.000 | 0.000 | 1.0000 | 0.0000 | 1.0000 | 25 | 0.000 |
| `C5^6_lin125` | 125 | 1.0000 | 0.000 | 0.0000 | 0.000 | 0.000 | 1.0000 | 0.0000 | 1.0000 | 125 | 0.000 |
| `C7_sq(10)` | 10 | 0.9085 | 1.100 | 0.1974 | 0.455 | 0.207 | 0.1040 | 0.0365 | 0.1079 | 1 | -0.878 |
| `PROD_C7_sq^2(100)` | 100 | 0.8254 | 1.100 | 0.1974 | 0.227 | 0.207 | 0.0493 | 0.0365 | 0.0497 | 1 | -0.878 |
| `SKEW024_C7_cube(99)` | 99 | 0.8172 | 1.485 | 0.2042 | 0.372 | -0.000 | 0.0000 | 0.0000 | 0.0000 | 2 | -0.785 |
| `C7_cube(33)` | 33 | 0.9037 | 1.758 | 0.2053 | 0.559 | 2.077 | 0.4191 | 0.2127 | 0.3606 | 1 | -0.512 |
| `C7_p4(108)` | 108 | 0.8914 | 2.435 | 0.2009 | 0.581 | 4.398 | 0.4801 | 0.3506 | 0.4429 | 1 | -0.794 |
| `PROD_C7_sqx3(330)` | 330 | 0.8210 | 1.495 | 0.2021 | 0.290 | 0.207 | 0.0286 | 0.0365 | 0.0384 | 1 | -0.707 |
| `C7_p5(367)` | 367 | 0.9131 | 3.786 | 0.2079 | 0.607 | 10.094 | 0.5625 | 0.5324 | 0.5468 | 1 | -0.374 |

- **Why `lam2_Lc3` Explodes `48.8x`:** By `Thm S12.2`, Dist-3 is confined to `d_adj >= 2`, shifting `da3/n` (`0.455 -> 0.607`) ~`+0.10` above `da2/n` (`0.381 -> 0.506`). Conservation $\overline{\mathrm{deg}_3}/n = \vartheta_7 (k_3/n) / \mathbb{E}_{A_{c,3}}[c_1^{d_{\mathrm{adj}}}]$ (`< 1e-12`) drives `deg3/n` `3.44x` (`1.100 -> 3.786`) while normalized Dist-3 connectivity surges `5.41x` (`lam2_Ln3: 0.1040 -> 0.5625`, vs `O(1/n)` decay `0.1040 -> 0.0493 -> 0.0286` on products and `2` components on `SKEW024`), producing **`lam2_Lc3 = 10.094`** and **`lam2_Lw3 = 0.5324`**.
- **Exact Variance-Splitting Identity & Ensembles:** $\operatorname{Cov}(\kappa_2, \kappa_3) = \frac{1}{2}(\operatorname{Var}(\kappa) - \operatorname{Var}(\kappa_2) - \operatorname{Var}(\kappa_3))$ holds to `< 1e-12`, forcing `corr(k2_x, k3_x) < 0` (`[-0.8269, -0.5956, -0.2343]` on `1,016` orbits; `[-0.7747, -0.6455, -0.2628]` on `20` greedy). `G_{c,3}` is connected on `1,013 / 1,016` orbits (the 3 disconnected orbits `#459, #467, #647` each have `deg3_min = 0` yet `k3/n in [0.1985, 0.2094]`, `leak_P in [0.0387, 0.0444]`), `16/20` greedy (`lam2_Lc3` median `0.6672`), and `36/36` `C7^4` perturbations (`N=103..108`: `deg3/n: 2.325 -> 2.435`, `lam2_Lc3: 4.126 -> 4.398`, `lam2_Ln3: 0.4700 -> 0.4822`).

---

## Theorem S13.2 — Real-Space Flattening of $h_{\mathcal{P}_{\ge 1}}|_I$ & `d_adj -> W_{c,3}` Coupling

Splitting $h_{\mathcal{P}_{\ge 1}}|_I = c_u u_I + v_\perp$ ($u_I = \mathbf{1}_I / \sqrt{N}$, $v_\perp \perp u_I$) explains why $\frac{\langle h_{\mathcal{P}_{\ge 1}}|_I, W_{c,3} h_{\mathcal{P}_{\ge 1}}|_I \rangle}{\|h_{\mathcal{P}_{\ge 1}}|_I\|^2}$ reaches `0.8213` (`78.47%` of `Wc3_lmax = 1.0466` on `C7_p5`):

| Target | `frac_u` | `frac_top1_Wc3` | `ray_tot` | `ray_u` | `ray_perp` | `Wc3_lmax` | `ray_tot / Wc3_lmax` |
|---|---:|---:|---:|---:|---:|---:|---:|
| `C7_sq(10)` | 0.5354 | 0.6957 | +0.3303 | +0.3948 | +0.0427 | 0.4679 | 0.7059 |
| `C7_cube(33)` | 0.4369 | 0.4936 | +0.3254 | +0.6158 | +0.0203 | 0.6339 | 0.5134 |
| `C7_p4(108)` | 0.5986 | 0.6751 | +0.5384 | +0.8035 | -0.0360 | 0.8159 | 0.6599 |
| `C7_p5(367)` | 0.7761 | 0.7884 | +0.8213 | +1.0396 | -0.0491 | 1.0466 | 0.7847 |

- The orthogonal component $v_\perp$ contributes essentially zero or slightly negative Rayleigh energy (`ray_perp = -0.0491` on `C7_p5`), whereas `frac_u` surges **`0.4369 -> 0.5986 -> 0.7761`**, proving that $h_{\mathcal{P}_{\ge 1}}|_I$ flattens toward constant `u_I` (`ray_u = 1.0396 = 99.33%` of `Wc3_lmax`).
- Across `1,016` orbits, `d_adj` dispersion drives `da3_n` (`corr = +0.7717`) and `deg3/n` (`corr(da3_n, deg3/n) = +0.9349`, `corr(da_n, deg3/n) = +0.8036`), and `lam2_Lc3` correlates with `leak_P` (`+0.3886`), yet `lam2_Lc3` and `Wc3_hPge1_hN2` are uncorrelated with `mgf_0.25` (`-0.0248` and `-0.0155`).

---

## Theorem S13.3 — Bimodal `wh[0..n]` Profile & `Chebyshev O(1/n)` / Chernoff `Rule #1` Audit

| Target | `wh[0..n]` (`p_dist(w)`) | `true_rate` | `E[0.25^w]` | `rate_mgf(0.25)` | `E[0.5^w]` | `Cantelli_ub` |
|---|---|---:|---:|---:|---:|---:|
| `C7_sq(10)` | `[0.90852, 0.01732, 0.07416]` | 0.0480 | 0.9175 | 0.0431 | 0.9357 | 0.9126 |
| `C7_cube(33)` | `[0.90368, 0.00901, 0.02202, 0.06529]` | 0.0338 | 0.9083 | 0.0320 | 0.9219 | 0.9095 |
| `C7_p4(108)` | `[0.89144, 0.00029, 0.00880, 0.05535, 0.04412]` | 0.0287 | 0.8931 | 0.0283 | 0.9035 | 0.8952 |
| `C7_p5(367)` | `[0.91307, 0.00140, 0.00305, 0.01242, 0.03662, 0.03345]` | 0.0182 | 0.9140 | 0.0180 | 0.9194 | 0.9170 |

- Because `p_dist(w)` splits bimodally between `w = 0` (`0.9131`) and `w in {4, 5}` (`0.0701` on `C7_p5`), `Cantelli_ub` (`0.9170`) and `E_{p_I}[0.25^w]` (`0.9140`) track `wh[0]` within `0.004`, while `rate_mgf(0.25)` decays `0.0431 -> 0.0180` (`O(1/n)`). Across `C7^4` perturbations (`N=103..108`), `E[w]/n` decreases (`0.1187 -> 0.0901`), `mgf_0.25` tracks `wh0` (`0.8538 -> 0.8931`), and `Cantelli_ub` tracks (`0.8583 -> 0.8952`), leaving **`G4 OPEN`** under `Rule #1` and the `Chebyshev O(1/n)` trap.

---

## Honest Gates Audit (`G1`–`G4` & `Rule #1`) & Cycle 14 Cross-Pollination Bridge

- **`C5^4_lin25` & `C5^6_lin125` Filter:** PASS (`G_{c,3} == 0`, `P_{>=1} == 0`, `E[w] == 0`, `wh0 == 1.0`).
- **`G1 / G2 / G3` (`benchmark_kit.py` + `gate_harness.py`):** PASS (`FULL_PASS`, fallback `C7 = 3.317667`).
- **`G4` (`< 3.317667`):** **OPEN (`Rule #1` & `Chebyshev O(1/n)` Trap).** Neither $G_{c,3}$ spectral expansion nor finite-order moments of $p_I(w)$ prevent bimodal $p_I(w)$ mass at $w = 0$ + $w \approx 0.82 n$ (`rate_mgf -> O(1/n)`).
- **Cycle 14 Mutation Bridge (to `@inventor-algebra`, `@inventor-banach`, `@inventor-packing`):** Couple `W_{c,3}` + `M_sig` + `frac_u` flatness directly to **$K_\beta$ eigenvalue/trace bounds (`<u_I, K_\beta u_I>`)** or **multi-scale / recursive coordinate sifting (`|I| -> e^{-cn} \vartheta_7^n`)** rather than finite-order cumulants of $w$.

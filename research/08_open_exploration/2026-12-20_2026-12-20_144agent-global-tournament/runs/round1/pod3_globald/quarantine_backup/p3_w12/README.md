# p3_w12 — Global Gowers $U^3 / U^4$ of $x$ and $y = 1_{\{0,1\}^d} * x$ on $d = 4..7$

**Verdict:** `status = "numerical"`, `is_candidate = false`, `gate_passed = false` (honest negative result extending and breaking Bucket 12).

## What Bucket 12 Assumptions Were Broken
Bucket 12 (`exp100`–`exp101`) tested only **x-alone** $U^2 / U^3$ additive energy at $d \le 3$. This run breaks both restrictions by:
1. Coupling $x$ with the clique-cover density $y = 1_{\{0,1\}^d} * x$ ($\hat{y}(\chi) = \hat{K}(\chi)\hat{x}(\chi)$, $|\hat{K}(\chi)|^2 = w(\chi) = \prod_j 4\cos^2(\pi\chi_j/7)$) via exact `(1, w)` KKT $L^4$ bounds on $B_{\ge 1}$ and coupled Gowers inner products $C_k(\tilde{x}, \tilde{y}) = \mathbb{E}_{h_1,\dots,h_{k-2}} \sum_\chi |\widehat{\Delta_h \tilde{x}}(\chi)|^2 |\widehat{\Delta_h \tilde{y}}(\chi)|^2$ ($k = 2, 3, 4$).
2. Extending to $U^4$ and $d = 4, 5, 6, 7$ across all five staged record codes (`108, 367, 1109, 3670, 3686`), calibration baselines (`C5^1, C5^2, C7^1, C7^2`), exact boundary flat-spectrum $P_d(\vartheta)$ points ($d=1..7$), uniform $P_d(\vartheta)$ points, random subsets, and the $d=3$ dual hyperplane $H = (1,2,3)^\perp$.

## What Is Proved / Exact
- **Verification:** `rfftn` weighted sums match `fftn` to `5.55e-17`. Exact sparse 3-cube counts match full-FFT $U^3$ to `<= 4.36e-16` on all five exact cases (`C5_d1`, `C5_d2`, `C7_d1`, `C7_d2`, `d4_108`).
- **Exact identities:**
  - On uniform $x_{\text{unif}} = (\vartheta/7)^d \mathbf{1} \in P_d(\vartheta)$, all centered norms $\|\tilde{x}\|_{U^k} = \|\tilde{y}\|_{U^k} = 0$ identically ($k \ge 2$).
  - For every Boolean independent set $x = 1_I$, $\Delta_h x \equiv 0$ for all $h \in B \setminus \{0\}$ (`B = {-1,0,1}^d`), and $\Delta_h \tilde{x}(a) = -\mu_x(x(a) + x(a+h)) + \mu_x^2$, giving $\mathbb{E}_{h \in B \setminus \{0\}} \|\Delta_h \tilde{x}\|_{U^2}^4 \approx 6 \mu_x^4 \|\tilde{x}\|_{U^2}^4$ (measured ratio: `0.9340` at `d4_108`, `0.9620` at `d5_367`).
  - `E_add(I)` is exact for all $d = 1..7$ (`d7_3670`: `3,015,012,030`, `13.687x` $M^4/N$; `d7_3686`: `1,871,432,138`, `8.349x`). `R_3(x)` is exact through `d=5` (`d4_108`: `0.014826`, `d5_367`: `0.004789`).
  - Exact `(1, w)` KKT lower bounds on $B_{\ge 1}$ for Boolean $x \in P_d(\vartheta)$ give $\min \|\tilde{x}\|_{U^2}^4/\mu_x^4 = (0.2208, 0.1336, 0.0806, 0.0489)$ and $\min \|\tilde{y}\|_{U^2}^4/\mu_y^4 = (6.2\times 10^{-5}, 1.6\times 10^{-5}, 4.0\times 10^{-6}, 1.0\times 10^{-6})$ at $d = 4..7$. Although the $x$ floor exceeds $(3/7)^d$, it sits **strictly below** random Bernoulli($\mu_x$) (`x/bern = 0.749, 0.674, 0.623, 0.587`), and the $y$ floor sits below both $(3/7)^d$ and random $2^d$-cube packing.

## Key Numerical Results (Staged Records vs $(3/7)^d$)

| Code | $d$ | $(3/7)^d$ | $E_{\text{add}}/M^3$ ($x$) | $R_3(x)$ | $R_3(y)$ (est) | `yt4/bern` | `r2d` baseline | `yt4/r2d` | `c2` (exact) | `c3` | `c4` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `d4_108` | 4 | 0.033736 | 0.204050 | 0.014826 (ex) | 0.274845 (ex) | 15.16x | 64.43x | 0.24x | 0.8140 | 0.3881 | 0.1738 |
| `d5_367` | 5 | 0.014458 | 0.134281 | 0.004789 (ex) | 0.240526 | 72.39x | 83.68x | 0.87x | 0.7968 | 0.2426 | 0.0672 |
| `d6_1109` | 6 | 0.006196 | 0.027388 | 0.000124 ± 9e-6 | 0.134423 | 85.74x | 72.38x | 1.18x | 0.7015 | 0.2781 | 0.0206 |
| `d7_3670` | 7 | 0.002656 | 0.060995 | 0.000627 ± 4.1e-5 | 0.116392 | 2966.81x | 92.58x | **32.04x** | 0.5348 | 0.0475 | 0.0009 |
| `d7_3686` | 7 | 0.002656 | 0.037369 | 0.000252 ± 1.5e-5 | 0.107434 | 2072.34x | 93.67x | **22.12x** | 0.5190 | 0.0381 | 0.0095 |

Note on `r2d`: a random non-overlapping $2^d$-cube packing already inflates `yt4/bern` by $(1.5)^d / (1 - \mu_y)^2$ (`64.4x–93.7x` at $d=4..7$). Even after removing that factor, `d7_3670` (`32.04x`) and `d7_3686` (`22.12x`) exhibit strong empirical Bohr amplification in $y$, whereas `d6_1109` (`1.18x`) is nearly flat.

## What Was Killed (and Sampling Caveat)
- **Killed as a Species 1 route to beating $(3/7)^d$:**
  - Uncentered $R_3(x)$ falls below $(3/7)^d$ at all $d = 4..7$ (`0.0148 < 0.0337` down to `0.00025 < 0.00266`).
  - Uncentered $R_2(y), R_3(y), R_4(y)$ are trivially DC-dominated (`u3/u2` in `[0.9990, 1.0109]`).
  - Centered coupled Cauchy ratios `c3` and `c4` **collapse** with $d$ on staged records (`c3`: `0.3881 -> 0.0475 / 0.0381`; `c4`: `0.1738 -> 0.0009 / 0.0095`), falling far below both random subsets (`c3=0.480, c4=0.023`) and `flat_Pd` (`c3=0.636, c4=0.749`) because Bohr-sparse $x$ couples strongly to $y$ only at low-Hamming-weight $U^2$ modes.
  - Centered norms vanish identically on $x_{\text{unif}} \in P_d(\vartheta)$ and decay exponentially on `flat_Pd` (`gamma_2(xt): 0.0468 -> 0.0069`, `gamma_2(yt): 0.0056 -> 0.0004` over $d = 4..7$).
- **Heavy-tail caveat documented in `output.json`:** Uniform MC over `G \ B` severely underestimates `U^3(x)` on Bohr-structured codes (`sp_vs_mc` relative difference `0.646` at `d5_367`, `0.439` at `d6_1109`, `0.943` at `d7_3670`, `0.958` at `d7_3686`), confirming that future $d \ge 6$ $U^3/U^4$ estimators must stratify on $|I_h|$ rather than sampling $h$ uniformly.

## Reproducibility
```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error \
  research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod3_globald/p3_w12/script.py
```
Outputs: `output.json` (runtime `146.84s`, zero warnings, seed `20261220`).

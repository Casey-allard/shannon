# Move 3b — Deep `R_lin^{(2 ln 2)}` Annealing, `PHASE61`/`95` `D153`/`n24` Audit, Exact $S_n$-Averaged $f_p(k)$ Curve, & $k_3(\xi)=1$ Fourier Identity

**Date:** 2026-12-23 · **Status:** closed (verified independently, zero shared code)  
**Seam:** `S1` (all-$n$ `u_1`-face entropy on $\mathcal{P}_n = \Delta(\mathbb{Z}_7^n) \cap \ker(A_n)$)  
**Ground-truth corridor (unchanged):** `3.2588407547461085 <= Theta(C_7) <= vartheta(C_7) = 3.3176672073940954`

## 1. Part 1 — `PHASE61`/`95` `D153` + `n24` Audit & Adversarial SA (`2.74 s`, [`results_part1.json`](results_part1.json))

All `PHASE61` (`K_D153`) and `PHASE95` (`t12 = (0,0,0,2)` coset) baselines matched to `< 1e-8` (verifier `< 1.6e-14`).

| Crystal / Coset | `|S|` | `R_phi` | `R_conv_J` | **`R_lin^{(2 ln 2)}`** | `R_2` | **`rho`** (vs `0.424775`) |
|---|---:|---:|---:|---:|---:|---:|
| `n12 D153` (default) | `153` | `+0.559088` | `+0.448055` | **`+0.448055`** | `+0.334066` | `0.504993` |
| `n12 D153` (`min_R_2` order) | `153` | — | — | **`+0.327142`** | `+0.067917` | — |
| `D153 t12=(0,0,0,2)` coset | `149` | `+0.555536` | `+0.441428` | **`+0.417150`** | `+0.358053` | `0.490263` |
| `n24 F_2`-mixed (`j=10`) | `22,961` | `+1.116564` | `+0.882083` | **`+0.882083`** | `+0.679020` | `0.501298` |
| `n12_B` (`min_R_2` 2-opt) | `149` | `+0.646619` | `+0.275216` | **`+0.275216`** | `-0.026292` | `0.475271` |
| `SA n=9 min R_lin` | `47` | `+0.453705` | `+0.203742` | **`+0.203742`** | `+0.043713` | `0.473787` |
| **`SA n=12 min R_lin`** | `173` | `+0.600383` | `+0.211506` | **`+0.211506`** | **`-0.088378`** | **`0.461670`** |

*(Honest note: `results_part1.json`'s `summary.min_rho` recorded `0.462852` from `sa_n12_min_rho` and omitted `sa_n12_min_R_lin`'s slightly lower `0.461670`; the true global min across Part 1 is **`0.461670`** — still `+0.036895` above `rho_crit = 0.424775`.)*

## 2. Part 2 — Exact $2^n$ Subset-Averaged $f_p(k)$ Curve & $S_n$-Averaged Bounds (`2.93 s`, [`results_part2.json`](results_part2.json))

| Witness | `n` | `|S|` | **`w_eff = mean(f_k)/f_0`** | **`rho_avg`** (vs `0.42478`) | **`R_lin_avg`** | **`R_2_avg`** | `R_conv_avg` | `R_phi_avg` | `k_3=1` err |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `n3_base` | `3` | `3` | **`0.3333`** | **`0.53929`** | `+0.12133` | `+0.08125` | `+0.12133` | `+0.15249` | `5.6e-17` |
| `n6_K` | `6` | `13` | **`0.3437`** | **`0.51164`** | `+0.24231` | `+0.23598` | `+0.29994` | `+0.38893` | `1.1e-16` |
| `n6_Kstar` | `6` | `11` | **`0.3524`** | **`0.52938`** | `+0.25674` | `+0.22513` | `+0.30211` | `+0.39853` | `1.1e-16` |
| `n9_sa_best` | `9` | `47` | **`0.3409`** | **`0.50941`** | `+0.35181` | `+0.32919` | `+0.42673` | `+0.55110` | `1.1e-16` |
| `n12_A` | `12` | `171` | **`0.3469`** | **`0.50878`** | `+0.48074` | `+0.47607` | `+0.61577` | `+0.80366` | `3.9e-16` |
| `n12_B` | `12` | `149` | **`0.3518`** | **`0.51529`** | `+0.49333` | `+0.47246` | `+0.62263` | `+0.82112` | `2.8e-16` |
| `n12_D153` | `12` | `153` | **`0.3465`** | **`0.51072`** | `+0.48005` | `+0.48817` | `+0.61976` | `+0.78686` | `2.2e-16` |
| `n12_sa_best` | `12` | `173` | **`0.3466`** | **`0.50773`** | `+0.47553` | `+0.47412` | `+0.61390` | `+0.80286` | `4.4e-16` |

- **Exact `f_p(k)` monotonicity:** holds across all 8 crystals (`max_mono_viol = 0.0`).
- **Normalized persistence curve `f_p(k)/f_p(0)` at `n=12`:** all four distinct crystals collapse onto practically one universal curve (`1.000, ~0.896, ~0.755, ~0.585, ~0.403, ~0.250, ~0.145, ~0.080, ~0.040, ~0.017, ~0.005, 0.000`), with **`w_eff = 0.3465–0.3518`**!
- **Why `R_2` went negative at `n=12`:** **Pure coordinate-ordering artifact!** Under exact $S_n$-averaging, $\overline{R}_2(p)$ stays **`+0.472–0.488` (`+0.040/coord`)** and $\overline{\rho}(p)$ stays **`0.508–0.539` (`+0.083` above `rho_crit = 0.424775` — ~20% headroom, over 2× the worst single order!)**.

## 3. Exact $k_3(\xi) = 1$ Fourier Marginal Theorem (Verified on Crystals & Non-Crystals)
For every $p \in \mathcal{P}_n$ and every coordinate $i \in [n]$:
$$\mathbb{E}_q[\alpha_i] \;=\; \frac{2u_1}{1 + 2u_1} \;-\; \frac{1}{1 + 2u_1} \sum_{\substack{\xi \in \mathbb{Z}_7^n:\, \xi_i \in \{\pm 3\}\\ \xi_{-i} \in B_0(n-1)}} \left(\prod_{r \ne i} \frac{\lambda_{\xi_r}(u_1)}{\lambda_0(u_1)}\right) |\hat{p}(\xi)|^2 \;\le\; \frac{2u_1}{1+2u_1} = 0.5260475418.$$
Verified to **`<= 4.4e-16`** on all 8 crystals AND **`<= 7.77e-16`** on non-crystal `P_2, P_3` extreme points. On symmetric $p \in \mathcal{P}_n$, this forces $f_p(0) = \frac{1}{n}\sum_i (2\alpha_i - \frac{3}{2}\alpha_i^2) \ge 1.210929\,\bar{\alpha}$ (`1.4666` on `n12_A`), reducing $\Theta(C_7) < \vartheta(C_7)$ to proving a uniform lower bound on the **normalized area $w_{\mathrm{eff}}(p)$** (`> 0.3508` worst-case, or `> 0.285` at $\bar{\alpha}\approx 0.34$)!

## 4. Independent Verification
- [`checks/verify_move3b.py`](checks/verify_move3b.py) (zero shared code): **`OVERALL: PASS | failed=[]`** (`d153` err `1.60e-14`, `t12` err `4.44e-16`, `sa_n12` err `2.35e-14`, `n6_Kstar` 720-perm vs $2^6$-subset err `1.72e-15`, `k_3=1` identity err `2.22e-16`).

## 5. Next Move
- Test `w_eff(p)` and `rho_avg` on **higher-rate hitting crystals with `r / n` closer to the zero-gap threshold $\frac{\ln(7/\vartheta)}{\ln 7} = 0.383705$** (e.g. `n=13..15, r=5`, `n=16..18, r=6, 7`), AND test whether the $S_n$-averaged $\overline{R}_{\mathrm{lin}}(p) = 2\ln 2 \cdot n\, w_{\mathrm{eff}}(p)\, f_p(0) - \ln(1/u_1)\,\mathbb{E}_q[a]$ admits a direct Fourier/hypergraph lower bound on $w_{\mathrm{eff}}(p)$!

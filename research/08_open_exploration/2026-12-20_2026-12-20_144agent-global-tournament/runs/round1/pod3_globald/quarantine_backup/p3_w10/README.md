# p3_w10 — Global Wasserstein / Talagrand Distance to Booleanity

**Pod:** `pod3_globald`  
**Status:** `killed` (`is_candidate: false`, `gate_passed: false`)  
**Closest closed buckets:** Bucket 20 ($\ell_\infty$ & degree-2/Shor optimal-face Booleanity), Bucket 25 (complete degree-2 RLT-2 + Shor/PSD + `edge=0`), Bucket 21 (pure $g$-Parseval water-filling), Bucket 12 ($U^2$ Cauchy–Schwarz additive energy).

## What Is Proved (`proved (written proof)`)

1. **Zero-Defect Equivalence (Non-Circularity Criterion):**  
   For any independent set $I \subseteq \mathbb{Z}_n^d$ in $C_n^{\boxtimes d}$ of size $|I| = \rho^d$ ($\rho \le \vartheta(C_n)$), its indicator $\mathbf{1}_I$ satisfies $\mathbf{1}_I \in [0,1]^{n^d}$, $\sum_v (\mathbf{1}_I)_v = \rho^d$, every $2^d$-clique sum $\le 1$, and $Q(\mathbf{1}_I) = \mathbf{1}_I^\top K^{\otimes d} \mathbf{1}_I = |I| = \rho^d$ (since $K^{\otimes d}(u-v)=0$ for all distinct $u,v \in I$). Hence $\mathcal{I}_d(\rho) \subseteq P_d(\rho) \cap \{0,1\}^{n^d}$, so for any metric, optimal-transport cost $W_p$ ($p \ge 1$), Hamming distance, or Talagrand convex distance $D$ with $D(z,z)=0$:
   $$\inf_{x \in P_d(\rho)} \inf_{z \in \mathcal{I}_d} D(x,z) > 0 \iff \text{no independent set of size } \rho^d \text{ exists in } C_n^{\boxtimes d}.$$
   In particular, on the $C_5^{\boxtimes 4}$ control (`c5_nonlinear_keyed_flat_4d`, $M = 25 = (\sqrt{5})^4$), every valid defect vanishes identically (`g = K_4 * 1_I ≡ 1.0`, `rel_B0_L2 = 0.0`, `TV(tau_I, Unif) = 0.0`).

2. **Exact Lovász-Kernel Data-Processing Lower Bounds (Conditional on $|I|/\vartheta^d < 1$):**  
   Define the symmetric probability measure $\kappa_1$ on $\{-1,0,1\} \subset \mathbb{Z}_n$ by $\kappa_1(0) = \vartheta/n$, $\kappa_1(\pm 1) = (1-\vartheta/n)/2$. Then $\hat{\kappa}_1(k) = (\vartheta/n)\hat{K}_{\mathrm{Lov}}(k) \ge 0$ vanishes at $k = \pm \lfloor n/2 \rfloor$, so $\mu_x * \kappa_1^{\otimes d} = \mathrm{Unif}(\mathbb{Z}_n^d)$ for every $x \in P_d(\vartheta)$. Setting $\nu_I = \mathbf{1}_I/|I|$ and $\tau_I = \nu_I * \kappa_1^{\otimes d}$, contraction/data processing gives, for all $x \in P_d(\vartheta)$ and all $p \ge 1$:
   - $W_p(\mu_x, \nu_I) \ge W_p(\mathrm{Unif}, \tau_I)$ for every translation-invariant metric on $\mathbb{Z}_n^d$;
   - $d_{\mathrm{TV}}(\mu_x, \nu_I) \ge d_{\mathrm{TV}}(\mathrm{Unif}, \tau_I) \ge (\vartheta/n)^d (1 - |I|/\vartheta^d)$;
   - $D_{\mathrm{KL}}(\nu_I \| \mu_x) \ge D_{\mathrm{KL}}(\tau_I \| \mathrm{Unif}) \ge d_{\mathrm{KL}}(\mathrm{Bern}((\vartheta/n)^d) \| \mathrm{Bern}(|I|/n^d))$;
   - Kantorovich–Rubinstein with $g_I = K^{\otimes d} * \mathbf{1}_I - |I|/\vartheta^d$: $W_1^{\text{metric}}(\mu_x, \nu_I) \ge (1 - |I|/\vartheta^d) / \mathrm{Lip}_{\text{metric}}(K^{\otimes d} * \mathbf{1}_I)$ and $d_{\mathrm{TV}}(\mu_x, \nu_I) \ge (1 - |I|/\vartheta^d) / (2\|g_I\|_\infty)$;
   - Discrete $H^{-1}$ / Benamou–Brenier $W_2$ (with mobility bound $\max(\mu_x, \nu_I) \le 1/|I|$): $W_2^{\text{Lee}}(\mu_x, \nu_I) \ge \big(\frac{1}{|I|n^d} \sum_{\chi \in B_0^d \setminus \{0\}} |\hat{\mathbf{1}}_I(\chi)|^2 / \lambda_L(\chi)\big)^{1/2}$.

## What Is Only Numerical / Computer-Assisted (`numerical`)

All results reproduced in 4.51 s by [script.py](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod3_globald/p3_w10/script.py) and saved to [output.json](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod3_globald/p3_w10/output.json):

### 1. Staged Record Codes & $C_5^{\boxtimes 4}$ Control (all verified zero-conflict)

| Code | $M$ | $M/\vartheta^d$ | `rel_B0_L2` | `W1_ham_KR_lb` | `W1_lee_KR_lb` | `W2_lee_Hneg1_lb` | `TV_tau_exact` | `TV_tau_lb` | `W1H_ball / T1_ub` | Cube `out/S` (rand / Poincaré) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `C5^4_kf` | 25 | 1.000000 | 0.000000 | 0.000000 | 0.000000 | 0.000000 | 0.000000 | 0.000000 | 0.5045 | 4.800 (5.760 / 1.800) |
| `C7^4_108` | 108 | 0.891441 | 0.069236 | 0.141337 | 0.222798 | 0.102645 | 0.062140 | 0.005478 | 0.3835 | 6.486 (6.727 / 1.962) |
| `C7^5_367` | 367 | 0.913066 | 0.059262 | 0.106526 | 0.151521 | 0.082197 | 0.038437 | 0.002079 | 0.4208 | 8.516 (9.037 / 2.109) |
| `C7^6_1109` | 1109 | 0.831639 | 0.043937 | 0.136596 | 0.246265 | 0.072185 | 0.068354 | 0.001908 | 0.4389 | 12.093 (14.282 / 2.777) |
| `C7^7_3670` | 3670 | 0.829538 | 0.017417 | 0.136944 | 0.241173 | 0.047135 | 0.088751 | 0.000916 | 0.4144 | 10.941 (18.043 / 3.007) |
| `C7^7_3686` | 3686 | 0.833155 | 0.020369 | 0.128029 | 0.231333 | 0.049148 | 0.083867 | 0.000896 | 0.4144 | 11.950 (17.938 / 2.990) |

*Note:* All `vs_Pd_theta_conditional_on_M` columns compare a fixed record code of size $M < \vartheta^d$ against $P_d(\vartheta)$; they are empirical measurements, **not** unconditional lower bounds over $P_d(\vartheta - \varepsilon)$.

### 2. Unconditional Bounds at $M = \lfloor \vartheta(C_7)^d \rfloor$ vs $(3/7)^d$

| $d$ | $\lfloor \vartheta^d \rfloor$ | `TV_tau_uncond_lb` | $(3/7)^d$ | Beats $(3/7)^d$? | Ratio |
|---:|---:|---:|---:|:---:|---:|
| 4 | 121 | `6.338742e-05` | `0.0337359434` | **No** | `0.001879` |
| 5 | 401 | `5.608726e-05` | `0.0144582614` | **No** | `0.003879` |
| 6 | 1333 | `4.351736e-06` | `0.0061963978` | **No** | `0.000702` |
| 7 | 4424 | `1.808745e-07` | `0.0026555990` | **No** | `0.000068` |

### 3. Bucket 20 / 25 Verification ($D_{14}^d \rtimes S_d$-Reduced RLT-2 + `C × C` + Shor/PSD + `edge=0`)

- $C_5^{\boxtimes 2,3,4}$ at $\sqrt{5}$: `FEASIBLE`, `phi_ub = 1.0`.
- $C_7^{\boxtimes d}$ at $\vartheta(C_7)$: `INFEASIBLE` for $d=1,2,3$; `FEASIBLE` with **`phi_ub = 1.0`** (`implied_bool_defect_lb = 0.0`) for $d=4,5,6,7$ (`35, 56, 84, 120` orbit vars).
- $C_7^{\boxtimes d}$ at $\rho = 3.30$: `INFEASIBLE` at $d=2$; `phi_ub = 1.0` for $d=3,4,5$.
- $C_7^{\boxtimes d}$ at $\rho = 3.26$: `phi_ub = 1.0` for $d=4,5,6$.
- Every optimal RLT-2 pseudo-moment autocorrelation $\gamma_o = a_o/(\sigma c)$ at $d=4..7$ satisfies exact uniform 1D marginal means (`mean_ham = rand_ham = 6d/7`, `mean_lee = rand_lee = 12d/7`), positive PSD spectrum (`max_lam_ratio = 0.0570, 0.0234, 0.0228, 0.0062`), `E_add/M^3 = 0.0808, 0.0366, 0.0181, 0.0076`, and `kl_gamma = 0.300, 0.245, 0.268, 0.179` nats (`marton_T1_gamma = 0.774..0.896`).
- Direct comparison of the staged $d=4$ FW feasible point (`booleanity_fw.json`, `phi_certified = 0.3277972`) against `C7^4_108`: `d_bool_l1/sigma = 0.927953`, `1 - phi = 0.672203`, `TV(mu_FW, nu_108) = 0.954320`, `||x_FW - 1_108||_1 / sigma = 1.800082`.

## What Was Killed (and Why)

1. **Unconditional Species 1 bound via $W_p$/TV/KL/Talagrand data processing:** Although $(\vartheta(C_7)/7)^d = 0.473952^d > 0.428571^d = (3/7)^d$, the factor $(1 - |I|/\vartheta^d)$ is only bounded away from $0$ if $\Theta(C_7) < \vartheta(C_7)$ is already assumed. Without that assumption ($|I| \le \lfloor \vartheta^d \rfloor$), the bound is $O(7^{-d}) \ll (3/7)^d$ and vanishes identically on $P_d(\vartheta - \varepsilon)$ whenever $|I| = (\vartheta - \varepsilon)^d$.
2. **Breaking Bucket 20 / 25 via 2-point OT, Marton $T_1$, Hamming-ball covering, or Poincaré cube-boundary inequalities:** All coordinatewise/cube Booleanity defects (`d_bool_l1/sigma >= 1 - Phi_d`, `1 - Psi_d = 1 - Phi_d` under `edge=0`, `Delta_TV_cube >= (2rho/7)^d(1 - Psi_d)`) drop to `0.0` at $d=4,5,6,7$ under RLT-2+`C×C`+PSD+`edge=0`, and all tested 2-point metric/entropy/boundary inequalities remain strictly slack on both the RLT-2 pseudo-moments and the staged record codes.

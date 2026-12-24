# Move 30 — `C_7^5` Boundary Energy & Amplitude/Phase Decomposition, and Theorem 30B-1 Sandwich Limit Collapse

**Date:** 2026-12-24  
**Status:** Verified (**`20/20 PASS, 0 FAIL`**, independent zero-shared-code local verifier [`checks/verify_move30.py`](checks/verify_move30.py))  
**Compute:** `wick` CPU (32-thread AMD Ryzen 9 9950X, `CUDA_VISIBLE_DEVICES=""`, `/usr/bin/python3 -B -W error`, `uint8 Z/256Z` bitshift LUTs + pure-FFT Dykstra PGA + `CLARABEL`/`SCS`); scratch cleaned (`WICK CLEAN`).

## Question
1. **Track 30A (`u_1`-Face `C_7^5` & `Gamma_j` Mechanism):**
   - Does unrestricted minimization of `mu/n` on `C_7^5` (`N = 16,807`) stay on the `p_2*`-tensor law (`p_2* ⊗ p_2* ⊗ p_1* = 0.202050`), and does any law violate `||p||_2^2 <= 7^{-10/3}`?
   - How does $\Gamma_j(p)$ split into its **amplitude ceiling** $\Gamma_j^{\mathrm{amp}}(p)$ vs **phase coherence** $\rho_j = \Gamma_j / \Gamma_j^{\mathrm{amp}}$?
   - Does degree-2 DNN break `min_mu = 0` at `C_7^1`, and how large is `RLT-4 C_7^3`?
2. **Track 30B (Theorem 30B-1 — Nonnegative Sandwich SDP Lower Bound on $\lim \vartheta'(H^{\boxtimes k})^{1/k}$):**
   - Does relaxing `X >= 0` to `-Z <= X <= Z` (or Hermitian `|X_{ij}| <= Z_{ij}`) with `Z >=_PSD 0, tr(Z) = 1` close the strict Schrijver gap on `P29_12, H_9, H_12b, H_12`?

## Track 30A — Results ([`move30a_c7pow5_and_gamma_anatomy_wick.py`](move30a_c7pow5_and_gamma_anatomy_wick.py))

### 1. Exact `C_7^5` (`N = 16,807`, 32-core pure-FFT Dykstra PGA, `b0_err <= 3.4e-15`)
- **Boundary-energy identity on `C_7^5`:** `max |mu_dir - (2vt/7)(u1-Gamma)| = 3.61e-16`.
- **`min_mu/5` (62 starts, `25.6s`):** **`0.20204992`** (`Gamma = 0.34180393`, `F0 = 0.370306`, `ratio / 7^{-10/3} = 0.60449`, `H_gap = 0.244879`, **`supp = 2,205 = 21×21×5`**) — exact **`p_2* ⊗ p_2* ⊗ p_1*`**, zero entangled gain across `n = 1..5`!
- **Chernoff tilt phase transition on `C_7^5` (`0` violations of `7^{-10/3}`):**
  - `t = 0.2`: `F = 0.832469` (`psi = -0.036672`, `supp = 2,205` — **`p_2* ⊗ p_2* ⊗ p_1*`**, `ratio = 0.60449`)
  - `t = 0.5`: `F = 0.689977` (`psi = -0.074219`, `supp = 1,029 = 49×21` — **`H_3 ⊗ p_2*`**, `ratio = 0.84592`)
  - `t = 1.0`: `F = 0.597269` (`psi = -0.103077`, `supp = 1,029`, `ratio = 0.84592`)
  - `t = 2.0`: `F = 0.542116` (`psi = -0.122455`, `supp = 1,029`, `ratio = 0.84592`)
  - `t = inf`: `F = 0.518204` (`psi = -0.131477`, `supp = 1,029`, `ratio = 0.84592`)

### 2. Amplitude-Ceiling vs Phase-Coherence Decomposition (`Gamma_j <= Gamma_j^{amp} <= 1`)

| Law | `Gamma` | `Gamma_amp` | Coherence `rho` | `mu/n` | `E_cond` | `max |c|/p` |
|---|---:|---:|---:|---:|---:|---:|
| `C5_2_I5` | `0.61803` | **`1.00000`** | `0.6180` | `0.00000` | `1.0000` | `1.0000` |
| `C7_1_p1` | `0.30798` | `0.30798` | `1.0000` | `0.23411` | `0.3080` | `0.5550` |
| `C7_2_p2*` | **`0.35026`** | `0.49777` | **`0.7037`** | **`0.19403`** | `0.5212` | `0.9162` |
| `C7_3_H3` | `0.28621` | **`1.00000`** | **`0.2862`** | `0.25475` | `1.0000` | `1.0000` |
| `C7_3_p2*xp1` | `0.33617` | `0.43451` | `0.7737` | `0.20739` | `0.3080..0.5212` | `0.9162` |
| `C7_4_p2*xp2*` | **`0.35026`** | `0.49777` | **`0.7037`** | **`0.19403`** | `0.5212` | `0.9162` |
| `C7_4_H3xp1` | `0.29165` | `0.82699` | `0.3527` | `0.24959` | `0.3080..1.0000` | `1.0000` |
| `C7_5_min_mu` | `0.34180` | `0.45981` | `0.7434` | `0.20205` | `0.3080..0.5212` | `0.9162` |
| `C7_5_max_F0` | `0.31183` | `0.79911` | `0.3902` | `0.23046` | `0.5212..1.0000` | `1.0000` |

- **Exact Structural Lesson:** Both `C_5^2 I_5` and `C_7^3 H_3` saturate **`Gamma_amp = 1.00000`** (`E_cond = 1.0000`), yet `H_3` has coherence **`rho = 0.2862 = w_{[1,2,3]}`** (vs `0.6180` on `I_5`), keeping `mu/3 = 0.25475`! Conversely `p_2*` runs the opposite tradeoff (lower `Gamma_amp = 0.49777`, higher `rho = 0.7037`). **Any all-$n$ proof of `mu/n >= c > 0` must bound phase coherence $\rho_j$ when $E_{\text{cond}} \to 1$.**

### 3. Degree-2 DNN Check & `RLT-4 C_7^3` Size
- **Degree-2 DNN on `C_7^1`:** collapses to `min_mu = -4.17e-11` (`Gamma = u_1 = 0.55495813`).
- **`RLT-4 C_7^3` exact orbit count:** `nx = 20, nt = 564, nq = 38,276`, `total_vars = 38,860` (`5.97s` to count).

## Track 30B — Results ([`move30b_schrijver_sandwich_limit_thm_wick.py`](move30b_schrijver_sandwich_limit_thm_wick.py))

### Theorem 30B-1 (Nonnegative Sandwich Lower Bound)
For any graph $H$, let $\vartheta'_{\mathrm{sand}}(H) := \max \{\langle J, X \rangle : X, Z \succeq 0,\, \operatorname{tr}(Z)=1,\, \operatorname{supp}(X),\operatorname{supp}(Z)\subseteq \overline{E}(H)\cup\Delta,\, -Z \le X \le Z\}$ (and Hermitian $\vartheta'_{\mathrm{hsand}}(H)$ with $|X_{ij}|\le Z_{ij}$). Then $W_k := (Z^{\otimes k} + \operatorname{Re}(X^{\otimes k}))/(1 + \operatorname{tr}(X)^k)$ is a valid Schrijver primal of $H^{\boxtimes k}$ for every $k \ge 1$, giving:
$$\vartheta'(H) \le \vartheta'_{\mathrm{sand}}(H) \le \vartheta'_{\mathrm{hsand}}(H) \le \lim_{k\to\infty} \vartheta'(H^{\boxtimes k})^{1/k} \le \vartheta(H).$$

### Empirical Discovery: Exact Single-Power Collapse `vt'_sand == vt'_hsand == vt'` on 11/11 Graphs!
- **All 11/11 graphs** (`C_5, C_7, H_8, P29_12, P37_12, H_9, SA_v9_7, SA_v10_3, H_12b, H_12, G_27`) satisfy `CLARABEL == SCS` (`<= 1.0e-7`) and **`vt'(H) == vt'_sand(H) == vt'_hsand(H)` to 7+ digits** — including **all 4 strict-gap graphs** (`P29_12: 3.303891 < 3.306352`, `H_9: 3.308519 < 3.313539`, `H_12b: 3.310930 < 3.314088`, `H_12: 3.310930 < 3.314723`)!
- **Dual signature on `H_9`:** `active (Z+X>=0)` has the **exact single pair `[1, 4]`** with dual **`0.0894139` (`= 0.178819 / 2`)** — half of `H_9`'s Schrijver dual!
- **Explicit `W_1, W_2, W_3` verified on `H_9` (`dim = 9, 81, 729`):** PSD (`min_eig >= -9.0e-11`), entrywise `>= -7.0e-14`, zero on edges (`<= 7.0e-14`), `tr = 1`, `<J, W_k>^{1/k} = 3.3085185`.
- **`B_2`-reduced `vt'_sand(H_9^2)`:** `10.9471734` (`rt = 3.3086513 == vt'(H_9^2)^{1/2}`, `diff = 1.4e-7`, `0.234s`).
- **`fixed_X0_ratio = X0/t_min`:** strictly below `vt'` on all strict-gap graphs (`H_9: 3.101153 < 3.308519`, `H_12: 3.085489 < 3.310930`, `P29_12: 3.106629 < 3.303891`, `P37_12: 3.254113 < 3.308519`).

## Artifacts
- Scripts: [`move30a_c7pow5_and_gamma_anatomy_wick.py`](move30a_c7pow5_and_gamma_anatomy_wick.py), [`move30b_schrijver_sandwich_limit_thm_wick.py`](move30b_schrijver_sandwich_limit_thm_wick.py)
- Outputs: [`move30a_c7pow5_and_gamma_anatomy_wick_out.json`](move30a_c7pow5_and_gamma_anatomy_wick_out.json), [`move30b_schrijver_sandwich_limit_thm_wick_out.json`](move30b_schrijver_sandwich_limit_thm_wick_out.json)
- Independent verifier: [`checks/verify_move30.py`](checks/verify_move30.py) (`20/20 PASS, 0 FAIL`)

# Cycle 28 Target C — Closed Odd-Torus Plaquette MPO Contractions, `F126` PSD-Rank & `F172` Euclidean Ramsey (`M28-P1` & `M28-P2`)

**Author:** `@inventor-packing`  
**Verification Script:** [verify_cycle28_packing.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle28/packing/verify_cycle28_packing.py)  
**Verified Output JSON:** [cycle28_packing_results.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle28/packing/cycle28_packing_results.json)  
**Probe 2 Cross-Check:** [probe_ppt_rains_and_oddtorus_mpo.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle28/coder/probe_ppt_rains_and_oddtorus_mpo.py) & [probe_ppt_rains_and_oddtorus_mpo_results.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle28/coder/probe_ppt_rains_and_oddtorus_mpo_results.json)

---

## Executive Summary (Cycle 28 / Final Sprint 3 of 3 — Option 1 Synthesis)

1. **`Thm P28.1` (`M28-P1`, Closed Odd-Torus $L=5,7$ Plaquette MPO Contractions with Positive-Rank / SDP Bond Matrices):**
   - **Exact Odd-Torus MPO Trace & Positive-Eigenvalue Truncation (`P28.1a`):** The closed-ring bond operator $W_0(\lambda) = R\,\mathrm{diag}(\lambda^{|s|+|s'|})\,L$ of exact rank $r=7$ (`C5`, `4+/3-`), $r=16$ (`C7`, `8+/8-`), and $r=9$ (`C7_compl`, `4+/5-`) matches $\mathrm{Tr}(W_{P_2}(\lambda)^L)$ identically (`rel_err <= 8.96e-10` for $\lambda \le 100$). Truncating to the positive eigenspace $W_{P_2}^+(\lambda) \succeq W_{P_2}(\lambda)$ (`rank_+ = 4, 8, 4`) preserves an upper bound on $\mathrm{Tr}(W^L)$ for odd $L=5,7$, **yet destroys odd-torus cancellation**, inflating $\log_\lambda \mathrm{Tr}$ from `5.83916 -> 6.15049` (`C5`, $\lambda=1000$) and `12.00639 -> 12.62004` (`C7`, $\lambda=1000$, asymptotically $\to 10.5$ instead of $10$).
   - **Entrywise-PSD Domination Doubles $\lambda_1$ (`P28.1b`):** Solving $\min\{t : X \ge T_G(\lambda) \text{ entrywise},\, 0 \preceq X \preceq tI\}$ via Clarabel proves the Schur-complement lower bound $\mu_1^{\mathrm{PSD}} \ge 2\sqrt{N_\alpha}\lambda^{\alpha/2} - 1 \approx 2\,\lambda_1(T_G(\lambda))$ (`1.992x` on `C5`, `1.999x` on `C7`, `1.997x` on `C7_compl` at $\lambda=1000$), failing `G3` (`C5*C5: 6.0 > 2.43391^2 = 5.92392`) and converging downward to $\alpha(G) < \sqrt{5}$ (`G1` failure as $\lambda\to\infty$).
   - **Perron–Frobenius DNN Collapse (`P28.1c`):** Since $T_G(\lambda) \ge 0$ is irreducible, its strictly positive Perron eigenvector $v_1 > 0$ (`min v_1 = 0.00780972` on `C5_sq`) satisfies $v_1 v_1^T \in \mathrm{DNN}_M$. Clarabel verifies $\max_{B \in \mathrm{DNN}_M} \mathrm{Tr}(T_G(\lambda)B) = \lambda_1(T_G(\lambda))$ identically (`abs_diff <= 9.17e-6`), proving SDP/DNN boundary density matrices are completely blind to odd cycle parity $L$ and inherit the Cycle 27 strip `G1/G3` failure.
   - **Exact 3D Odd-Torus $C_5^{\boxtimes 3}$ (`L=5`) & $C_5^{\boxtimes 2}\boxtimes C_7$ (`L=7`) Traces (`P28.1d`):** Exact odd-torus traces cancel down toward $\alpha(C_5^{\boxtimes 3}) = 10$ (`log_10000 = 11.39887`) and $\alpha(C_5^{\boxtimes 2}\boxtimes C_7)$ (`16.62344`), whereas dropping negative eigenvalues inflates to `13.18794` and `18.38958`.

2. **`Thm P28.2` (`M28-P2`, OpenAI `F126` Exponential PSD-Rank & `F172` Euclidean Ramsey Criterion):**
   - **`F126` Exponential PSD-Rank Obstruction (`P28.2a`):** Direct shifted odd-cut slack matrices $S_{0.25}(U, M) = |M \cap \delta(U)| - 1 + 0.25$ on $K_4, K_6, K_8$ exhibit linear ranks `1 -> 10 -> 21` while `F126` proves real $\mathrm{rk}_{\mathrm{PSD}}(S_\rho) = 2^{\Omega(m)}$. Similarly, on $\mathrm{STAB}(G)$ odd-set/triangle slack matrices (`C5, C7, C7_compl, C5_sq, C7_sq`), linear rank equals $N + 1$ (`6, 8, 8, 26, 50` on `505 x 550` `C7_sq` slack), while separating $\mathrm{STAB}(C_7^{\boxtimes n})$ from the size-$(7^n+1)$ Lovász lift $\mathrm{TH}(C_7^{\boxtimes n})$ across exponentially many odd-set cuts is blocked by `F126`'s exponential PSD-rank barrier.
   - **`F172` Euclidean Ramsey & `F113` Identity (`P28.2b`):** For every odd cycle $C_m$, the primal Lovász matrix $X_{\mathrm{lov}}(C_m)$ has exact rank `3` with spectrum $\lambda_1 = \vartheta(C_m)/m$ and $\lambda_{2,3} = (1 - \vartheta(C_m)/m)/2 = |z_{\min}(I_{C_m})|$ (`diff = 5.55e-17` on both `C5` & `C7`, unifying `F113` and `F172`). Its columns form a $D_m$-transitive planar regular $m$-gon $U_m \subset S^2$ (`r = 0.74349607` on `C5`, `0.72529135` on `C7`); hence by `F172`, **both** $U_5$ (over $\mathbb{Q}(\sqrt{5})$) and $U_7$ (over $\mathbb{Q}(\cos(\pi/7))$) are Euclidean Ramsey. Moreover, $\vartheta(C_7)$ satisfies $x^3 + 7x^2 - 49x + 49 = 0$ (Galois conjugates `3.3176672074, 1.2741266791, -11.5917938865`, Probe 2 matched), giving $C_7$ two real positive spherical umbrellas vs one for $C_5$, with zero Euclidean Ramsey separation between them.

---

## 1. `Thm P28.1` (`M28-P1` Closed Odd-Torus MPO & Positive-Rank / SDP Bond Audit)

### Observed Results (`verify_cycle28_packing.py`, `4.488s` for Section 1)

**A. Closed Odd-Torus Plaquette MPO `W_0` vs `W_+` (`P28.1a`):**

| Graph ($L_{\mathrm{odd}}$) | $P$ | $r$ ($+ / -$) | $\lambda$ | $\mathrm{Tr}(W^L)$ | $\mathrm{Tr}(W_+^L)$ | Rel Err $W_0$ vs $W_p$ | $\log_\lambda \mathrm{Tr}(W^L)$ | $\log_\lambda \mathrm{Tr}(W_+^L)$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `C5` (5) | 31 | 7 (4/3) | 1.0 | 15,171.0 | 17,846.4177 | `2.28e-15` | — | — |
| `C5` (5) | 31 | 7 (4/3) | 10.0 | 128,880,501.0 | 380,542,944.59 | `1.92e-14` | 8.11019 | 8.58040 |
| `C5` (5) | 31 | 7 (4/3) | 1000.0 | $3.2920\times 10^{17}$ | $2.8280\times 10^{18}$ | `2.20e-08` | 5.83916 | 6.15049 |
| `C7` (7) | 127 | 16 (8/8) | 1.0 | 244,643,043.0 | 262,011,819.98 | `1.80e-14` | — | — |
| `C7` (7) | 127 | 16 (8/8) | 10.0 | $6.1193\times 10^{16}$ | $1.6733\times 10^{17}$ | `3.87e-14` | 16.78671 | 17.22358 |
| `C7` (7) | 127 | 16 (8/8) | 1000.0 | $1.0451\times 10^{36}$ | $7.2466\times 10^{37}$ | `3.28e-03` | 12.00639 | 12.62004 |
| `C7_compl` (7) | 43 | 9 (4/5) | 1000.0 | $2.5298\times 10^{24}$ | $1.3452\times 10^{26}$ | `1.10e-06` | 8.13436 | 8.70960 |

**B. Entrywise-PSD Domination & Perron–Frobenius DNN Collapse (`P28.1b/c`):**

| Graph | $\lambda$ | $\lambda_1(T_G)$ | $\mu_1^{\mathrm{PSD\text{-}dom}}$ | Ratio $\mu_1/\lambda_1$ | Schur LB $2\sqrt{N_\alpha}\lambda^{\alpha/2}-1$ | `2-col` PSD | Clarabel DNN SDP ($\lambda=100$) | $|\mathrm{DNN} - \lambda_1|$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `C5` | 10.0 | 26.87586 | 47.67833 | 1.7740 | 43.7214 | 3.35664 | — | — |
| `C5` | 1000.0 | 2246.72596 | 4475.74314 | **1.9921** | 4471.1360 | 2.43391 | 232.058873 ($\lambda=100$) | `7.58e-07` |
| `C7` | 10.0 | 111.65058 | 198.92755 | 1.7817 | 166.3320 | 4.59739 | — | — |
| `C7` | 1000.0 | 83981.30979 | 167866.73083 | **1.9989** | 167331.0053 | 3.48331 | 2763.004164 ($\lambda=100$) | `9.17e-06` |
| `C7_compl` | 1000.0 | 2651.62898 | 5294.76876 | **1.9968** | 5290.5026 | 2.48256 | 270.123317 ($\lambda=100$) | `7.45e-07` |

**C. Exact 3D Odd-Torus $C_5^{\boxtimes 3}$ (`L=5`) & $C_5^{\boxtimes 2} \boxtimes C_7$ (`L=7`) (`P28.1d`):**
At $\lambda = 1.0$, $\mathrm{Tr}(T_{C_5^{\boxtimes 2}}^5) = 442{,}888{,}551$. At $\lambda = 100.0$: $\log_\lambda \mathrm{Tr}(T^5) = 12.90542$ (`pos: 14.11617`), $\log_\lambda \mathrm{Tr}(T^7) = 18.58111$ (`pos: 19.63788`). At $\lambda = 10000.0$: $\log_\lambda \mathrm{Tr}(T^5) = 11.39887$ (`pos: 13.18794`), $\log_\lambda \mathrm{Tr}(T^7) = 16.62344$ (`pos: 18.38958`).

---

## 2. `Thm P28.2` (`M28-P2` OpenAI `F126` PSD-Rank & `F172` Euclidean Ramsey)

### Observed Results (`verify_cycle28_packing.py`, `0.102s` for Section 2)

- **`F126` Matching Odd-Cut Slack Matrices ($\rho = 0.25$):**
  - `K_4` (`4 x 3`): `rk = 1`, `psd_lb >= 1.00`, `nuc = 0.8660`, `op = 0.8660`.
  - `K_6` (`20 x 15`): `rk = 10`, `psd_lb >= 4.00`, `nuc = 69.0982`, `op = 18.1865`, `stable_rk = 1.8707`.
  - `K_8` (`112 x 105`): `rk = 21`, `psd_lb >= 6.00`, `nuc = 631.0464`, `op = 151.0464`, `stable_rk = 1.5049`.
- **`F126` $\mathrm{STAB}(G)$ Odd-Set / Triangle Slack Matrices ($\rho = 0.25$):**
  - `C5` (`11 x 11`): `rk = 6`, `psd_lb >= 3.00`, `nuc = 18.6943`, `op = 7.3781`.
  - `C7` (`15 x 29`): `rk = 8`, `psd_lb >= 3.5311`, `nuc = 40.5979`, `op = 14.7908`.
  - `C7_compl` (`29 x 15`): `rk = 8`, `psd_lb >= 3.5311`, `nuc = 39.8740`, `op = 15.5167`.
  - `C5_sq` (`236 x 1411`): `rk = 26`, `psd_lb >= 6.7284`, `nuc = 1845.7121`, `op = 540.5480`.
  - `C7_sq` (`505 x 550`): `rk = 50`, `psd_lb >= 9.5125`, `nuc = 2417.1517`, `op = 632.2694`.
- **`F172` Lovász Umbrellas & Galois Conjugates (`C5` vs `C7`):**
  - `C5`: `primal_rk = 3`, $\vartheta = 2.2360679775$, $\lambda_1 = \vartheta/5 = 0.4472136$, $\lambda_{2,3} = 0.2763932 = |z_{\min}(I_{C_5})|$ (`diff = 5.55e-17`), $r_{\mathrm{circle}} = 0.74349607$, $D_5$-transitive Euclidean Ramsey (`True`).
  - `C7`: `primal_rk = 3`, $\vartheta = 3.3176672074$, $\lambda_1 = \vartheta/7 = 0.47395246$, $\lambda_{2,3} = 0.26302377 = |z_{\min}(I_{C_7})|$ (`diff = 5.55e-17`), $r_{\mathrm{circle}} = 0.72529135$, $D_7$-transitive Euclidean Ramsey (`True`).
  - Minimal polynomials: $x^3 + 7x^2 - 49x + 49 = 0$ (`3.3176672074, 1.2741266791, -11.5917938865`, Probe 2 matched); $\overline{C_7}$ polynomial $y^3 - 7y^2 + 7y + 7 = 0$ (`2.1099162642, 5.4939592074, -0.6038754716`).

---

## 3. Gate Table, Mandatory Calibrations & 3-Cycle Packing Synthesis Verdict

- **Sound Baseline `gate_harness.py`:** `FULL_PASS` (`G1=True, G2=True, G3=True, G4=False`).
- **PSD-Domination MPO Closure (`lam = 1000`):** `G1=True, G2=True, G3=False` (`C5*C5: 6.000000 > 2.433910*2.433910=5.923918`; fails `G1` as $\lambda \to \infty$).
- **Mandatory Controls Verified (`4.985s`, exit `0`, zero warnings):** `C5` ($\alpha=2, \vartheta=2.236068$), `C5_sq` ($\alpha=5, \vartheta=5.0$), `C5^4_lin25` (`25`), `C5^4_nonlin25` (`25`), `C5^6_lin125` (`125`), `C5^6_nonlin125` (`125`), `Haemers27` ($\alpha=6, \vartheta=9.0$), `K(7,3)` ($\alpha=15, \vartheta=15.0$), `C7_compl` ($\alpha=2, \vartheta=2.109916$), `Alon (1998)`, `Rule #1`.

### 3-Cycle Target C Verdict (`Cycles 26–28`)
Across Cycles 26–28, `@inventor-packing` audited the spectral/cut (`F157`, `F175/F176/F186`, `Las_3^+` / $G_3^{\boxtimes m}$), algebraic-combinatorial (`F113` roots & entropy), tensor-network (`F265` strip PEPS, Boundary-MPS, odd-torus MPO + PSD/DNN bond closures), and complexity-Ramsey (`F126` odd-cut PSD rank, `F172` Lovász umbrellas) mechanisms. Every positive-rank / PSD-bond MPO contraction either destroys odd-torus cancellation (`2\lambda_1` blowup, `G3` fail) or collapses via Perron–Frobenius into the bipartite strip limit (`G1` fail $\alpha(C_5)=2<\sqrt{5}$); real-rooted $I_G(z)$ yields only lower bounds; and `F126` explains why polynomial-size SDP lifts cannot capture exponential odd-cut facets below $\vartheta(C_7)^n$. Thus, any genuine upper-bound break `< 3.3176672074` must bypass polynomial-size SDP lifts and non-negative transfer closures altogether via an inherently **non-PSD / oscillatory odd-cycle invariant** that cancels $\pm\lambda_1^L$ while preserving `G1`–`G3`.

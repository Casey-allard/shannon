# Cycle 23 Target D (`@inventor-sift`): Boolean Fourier Cubic Convolution, Lovász $Z_n$ Spillover & `Rule #1` Audit

- **Script:** [verify_cycle23_sift.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle23/sift/verify_cycle23_sift.py) (`7.86s`, exit `0`, zero warnings, `gate_harness=FULL_PASS (1.886s)`)
- **Results:** [cycle23_sift_results.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle23/sift/cycle23_sift_results.json) (`max_coder_cross_check_err = 4.441e-16` across `11` witnesses vs `#694`)
- **Gate Verdict:** `G1=PASS`, `G2=PASS`, `G3=PASS`, `G4=FAIL` (`3.258839 <= Theta(C_7) <= 3.317667`; `Rule #1` proves fixed-shell spillover & `U^2/U^3` ratios decay exponentially under tensor powers)

---

## 1. Theorem S23.1 — Exact Lovász $Z_n$ Decomposition, $\{0,1,6\}^n$ Suppression & Boolean Cubic Convolution

For $C_m$ ($m \in \{5, 7\}$), the optimal Lovász dual matrix $Z_1 = \vartheta_m I + \frac{m-\vartheta_m}{2} A_1$ has $\lambda_0 = m$, nullshell $\lambda_{Q_-} = 0$ ($Q_-=\{2,3\}$ on $C_5$; $Q_-=\{3,4\}$ on $C_7$), and on $C_7$: $\lambda_{1,6}/\vartheta_7 = 1.692021 > 1$, $\lambda_{2,5}/\vartheta_7 = 0.753020 < 1$. Defining $\mathcal{P}_n := \{0,1,2,5,6\}^n \setminus \{0\}$ (`C7`) or $\{0,1,4\}^n \setminus \{0\}$ (`C5`), $\mathcal{N}_n := \mathbb{Z}_m^n \setminus (\mathcal{P}_n \cup \{0\})$, and $\Lambda(\xi) := \prod_{i=1}^n (\lambda_{\xi_i}/\vartheta_m)$, **every** arbitrary independent set $I \subset \mathbb{Z}_m^n$ ($\alpha := |I|/m^n$) satisfies:

1. **Exact $Z_n$ Residual Identity:** $\sum_{\xi \in \mathcal{P}_n} \Lambda(\xi) |\widehat{\mathbf{1}_I}(\xi)|^2 = \alpha\left(1 - \frac{|I|}{\vartheta_m^n}\right)$.
2. **Exact $Q_-^n + Q_-^n = \{0,1,6\}^n$ Exponential Ceiling:** Since $\Lambda(\xi) \ge 1.692021^n$ on $S_{016} := \{0,1,6\}^n \setminus \{0\}$:
   $$\frac{\|\widehat{\mathbf{1}_I}|_{S_{016}}\|_2^2}{\alpha} \le 1.692021^{-n}\left(1 - \frac{|I|}{\vartheta_7^n}\right).$$
3. **Boolean Cubic-Convolution Identity ($\mathbf{1}_I^2 = \mathbf{1}_I$):** Writing $\widehat{\mathbf{1}_I} = \widehat{f}_0 + \widehat{f}_N + \widehat{f}_P$, $(1-2\alpha)\widehat{f}_P = (\widehat{f}_N*\widehat{f}_N)|_P + 2(\widehat{f}_N*\widehat{f}_P)|_P + (\widehat{f}_P*\widehat{f}_P)|_P$, and $\alpha(1-3\alpha+2\alpha^2) = T_{NNN} + T_{NNP} + T_{NPP} + T_{PPP}$ (`|T_NNP| <= 3 ||(fN*fN)_P||_2 ||f_P||_2 / alpha`):

| Witness | $|I|$ | $1 - |I|/\vartheta^n$ | $P/\alpha$ | $P_{016}/\alpha$ (ceil) | $T_{NNP}$ (`CS ub`) | $\Lambda_P(\widehat{f}_N^2)/\alpha$ | $E/|I|^3$ | $\Pi(I)^{1/(2n)}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `C5_sq(5)` | 5 | `0.0000` | `0.0000` | `0.0000` (`0.000`) | `0.0000` (`0.0000`) | `0.0000` | `1.0000` | `2.2361` |
| `C5^4_lin25` | 25 | `0.0000` | `0.0000` | `0.0000` (`0.000`) | `0.0000` (`0.0000`) | `0.0000` | `1.0000` | `2.2361` |
| `C5^4_nonlin25` | 25 | `0.0000` | `0.0000` | `0.0000` (`0.000`) | `0.0000` (`0.0000`) | `0.0000` | **`0.5200`** | `2.2361` |
| `C5^6_nonlin125` | 125 | `0.0000` | `0.0000` | `0.0000` (`0.000`) | `0.0000` (`0.0000`) | `0.0000` | **`0.1693`** | `2.2361` |
| `C7(3)` | 3 | `0.0958` | `0.0906` | `0.02933` (`0.05659`) | `0.1144` (`0.2010`) | `0.0838` | `0.7037` | `3.3018` |
| `C7_sq(10)` | 10 | `0.0915` | `0.0685` | `0.01330` (`0.03195`) | `0.1341` (`0.1592`) | `0.0853` | `0.4700` | `3.3995` |
| `C7_cube(33)` | 33 | `0.0963` | `0.0667` | `0.00213` (`0.01988`) | `0.1530` (`0.1596`) | `0.0766` | `0.2475` | `3.5017` |
| `C7^4_shift105` | 105 | `0.1333` | `0.0596` | `0.00126` (`0.01627`) | `0.1521` (`0.1542`) | `0.1074` | `0.3434` | `3.5645` |
| `C7_p4(108)` | 108 | `0.1086` | `0.0680` | `0.00223` (`0.01324`) | `0.1691` (`0.1710`) | `0.0836` | `0.2025` | `3.6169` |
| `C7_p5(367)` | 367 | `0.0869` | `0.0582` | `0.00052` (`0.00627`) | `0.1517` (`0.1521`) | `0.0679` | `0.1365` | `3.7097` |
| `C7_p6(1109)` | 1109 | `0.1684` | `0.0383` | `0.00066` (`0.00717`) | `0.1041` (`0.1044`) | `0.1477` | `0.0404` | `3.6831` |

- `Haemers27` ($Z_{H27}=9I+1.8A_H$, unique eigs `{0, 10.8, 27}`): exact `positive_shell_residual = 1/3 = 1 - 6/9`.

---

## 2. Theorem S23.2 — `Rule #1` Tensor-Power Obstruction & Nonlinear-`C5` Audit

1. **Nonlinear `C5` Falsifies Energy/Wiener Barriers (`G1`):** Explicit nonlinear optimal `C5^4_nonlin25` and `C5^6_nonlin125` achieve $|I| = \vartheta_5^n$ with $P/\alpha = 0$ while driving $E/|I|^3 = 0.5200 \to \mathbf{0.1693}$ (`< C7_p4`'s `0.2025`), $U^3$-octa ratio `octa/|I|^4 = 0.2000`, and Wiener norm $\|f\|_A = \|\widehat{f}\|_{\ell^1} = \mathbf{3.870} > 1$. Thus neither $E/|I|^3 < 1$, `octa/|I|^4 < 1`, nor $\|f\|_A > 1$ blocks $\Theta = \vartheta$.
2. **`Rule #1` Exponential Tensor-Power Decay:** For any fixed-$d$ independent set $I_d \subset \mathbb{Z}_7^d$ with $p_d := \alpha_d + P/\alpha_d \in (\alpha_d, 1)$, under Cartesian powers $I_{dm} = I_d^{\times m}$:
   $$\frac{\|\widehat{f}_P\|_2^2}{\alpha_{dm}} = p_d^m - \alpha_d^m \to 0, \qquad \frac{T_{NNP}}{\alpha_{dm}} \to 0, \qquad \frac{T_{NNN}}{\alpha_{dm}} \to 1, \qquad \frac{E(I_{dm})}{|I_{dm}|^3} = \left(\frac{E(I_d)}{|I_d|^3}\right)^m \to 0.$$
   Verified on `C7_sq(10)^{1,2,3}` (`P/a: 0.0685 -> 0.0326 -> 0.0117`; `T_NNP: 0.1341 -> 0.0883 -> 0.0343`; `T_NNN: 0.3424 -> 0.7899 -> 0.9403`; `E/|I|^3: 0.4700 -> 0.2209 -> 0.1038`) and `C7_cube(33)^{1,2}` (`P/a: 0.0667 -> 0.0173`; `T_NNP: 0.1530 -> 0.0496`).
3. **$\Lambda$-Weighted Spillover Tautology & Surviving Channel:** Because $\widehat{g_N^2}|_P = (1-2\alpha)\widehat{f}_P - 2(\widehat{f}_N*\widehat{f}_P)|_P - (\widehat{f}_P*\widehat{f}_P)|_P$, $\Lambda_P(\widehat{f}_N^2)/\alpha$ merely tracks $1 - |I|/\vartheta_7^n$ (`0.2440` vs `0.2501` on `C7_sq^3`). Only the multiplicative $\mathcal{P}_n\cup\{0\}$-norm $\Pi(I) = 7^{2n}\sum_{Z_+\cup\{0\}} |\widehat{f}|^2$ ($\Pi(I_1\times I_2)=\Pi(I_1)\Pi(I_2)$) and the sub-unit `{2,5}^n` channel ($\Lambda = 0.753020^n < 1$) survive `Rule #1`.

---

## 3. Calibrations & Cross-Pollination Bridge (`M23-S1`)

- **Cross-Checks & Controls:** `max_coder_cross_check_err = 4.441e-16` across all `11` shared witnesses with `#694`; `calibration_sizes`: `C5=2, C5_sq=5, C5^4_lin25=25, C5^6_lin125=125, C7=3, C7_compl=2, C7_sq=10, Haemers27=6, C7_compl_p4=17`; Alon (1998) single-target soundness, `Rule #1`, and `gate_harness.py = FULL_PASS (1.886s)` verified.
- **Cross-Pollination Bridge (`-> @inventor-banach`, `@inventor-packing`, `@inventor-algebra`):** Fixed-shell Boolean cubic convolution collapses exponentially on $I_d^{\times m}$, so Fourier upper bounds must target **multi-copy `{2,5}^n` Delsarte/SDP/Terwilliger positivity** (`@inventor-banach`) or **non-Fourier geometric/blind-spot subadditivity** (`@inventor-packing`).

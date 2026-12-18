# Cycle 8 Frontier C (`@inventor-packing`): Diagnosing $\overline{Q}_k \to \vartheta_7$ Exponential Smearing & Non-Smearing Extensive Potentials $\Psi$

**Deliverables:**
- Report: `/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle8/packing/cycle8_packing.md`
- Standalone Verification Script: `/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle8/packing/verify_cycle8_packing.py` (`0.51s`, `1T`, `2 GiB prlimit`, `-B -u -W error`, exit `0`, zero warnings, zero `__pycache__`)
- Cross-check baseline: `@lab-coder`'s `cycle8/coder/probe_qbar_decay_and_vrana_results.json` (`< 1e-5` exact agreement across all 12 targets)

---

## 1. Theorem P8-1: Exact Diagnosis of `R_k -> th7` Exponential Smearing

Let $I \subset \mathbb{Z}_m^n$ be an independent set of size $N = |I|$, $M_{\mathrm{dual}} = I + c_1 A_m$ ($c_1 = (2\cos(\pi/m))^{-1}$), and let $p_I(\xi) = \frac{|\widehat{\mathbf{1}_I}(\xi)|^2 \prod_{j=1}^n \lambda_1^d(\xi_j)}{m^n |I|}$ be the normalized Lovász dual spectral probability distribution ($\sum_\xi p_I(\xi) = 1$, $p_I(0) = |I|/\vartheta_m^n$, weight histogram $\mathrm{wh}[w] = \sum_{w(\xi)=w} p_I(\xi)$).

### Theorem P8-1 (Parseval Marginal Smearing & Non-Product vs Product Dichotomy)
1. **Exact Parseval Marginal Identity:** For every stage $k \in \{0, \dots, n\}$,
   $$\overline{Q}_k(I) = \mathbb{E}_{|S|=k}\!\bigl[\langle \pi_S, M_{\mathrm{dual}}^{\otimes S^c} \pi_S\rangle\bigr], \qquad \pi_S(y) := \sum_{x_S \in \mathbb{Z}_m^S} \mathbf{1}_I(x_S, y) \in \mathbb{Z}_{\ge 0}.$$
   Taking Fourier transforms gives $\overline{Q}_k(I) = |I| \vartheta_m^k \mathbb{E}_{w \sim \mathrm{wh}}\!\bigl[\binom{n-w}{k}/\binom{n}{k}\bigr]$, hence:
   $$\frac{\Lambda_k(I)}{\overline{Q}_k(I)} = 1 - \frac{|I|/\vartheta_m^n}{\mathbb{E}_{w \sim \mathrm{wh}}\!\left[\binom{n-w}{k}/\binom{n}{k}\right]}, \qquad \sum_{k=1}^n \log\frac{\vartheta_m}{R_k(I)} = \log\frac{\vartheta_m^n}{|I|}.$$
2. **Why Optimal Non-Product Sets Collapse Exponentially ($\Lambda_k/\overline{Q}_k \sim \vartheta_7^{-k}$):**
   On optimal non-product sets (`C7_cube` orbits `#0, #91, #419, #928`, `C7_p4`, `C7_p5`), summing over $S$ smears Boolean $\mathbf{1}_I \in \{0,1\}$ into flat integer projections $\pi_S(y)$ (`mean ||pi_S||_2^2 / |I|` rises `[1.0, 1.024, 1.363, 7.585, 52.494, 367.0]` on `C7_p5`), while the non-DC spectral mass of $p_I$ concentrates sharply at high Hamming weight $w \in \{n-1, n\}$ (`80.6%` of non-DC mass on `C7_p5`, `91.6%` on `C7_p4`, `67.8%` on `C7_cube`; conditional mean $\mathbb{E}[w \mid w>0]/n \in [0.8247, 0.8751]$). Since $\binom{n-w}{k}/\binom{n}{k}$ annihilates $w > n-k$ immediately at $k \ge 1,2$, $\Lambda_k / \overline{Q}_k$ collapses **exponentially** at rate $\approx \vartheta_7^{-k}$ (`0.08693 -> 0.01642 -> 0.00327 -> 0.00095 -> 0.00031` on `C7_p5`; super-exponential `0.10856 -> 0.02029 -> 0.00181 -> 0.00008` on `C7_p4`), locking **`81.8%`–`86.9%`** of $\sum_{k=1}^n \log(\vartheta_7/R_k)$ into $k=1$ alone.
3. **Why Product Controls Resist Exponential Decay:**
   On product controls (`C7_sq^2`, `C7_cube*C7`, `C7_sq*C7_cube`, and analytic `C7_sq^m` up to $m=5, n=10$), $p_{I_1 \times I_2} = p_{I_1}\otimes p_{I_2}$ gives extensive mean weight $\mathbb{E}[w] = 0.08282\, n$ ($\mathbb{E}[w\mid w>0]/n \approx 0.463\text{--}0.474$ at $n=4,5$). Thus $\Lambda_k / \overline{Q}_k$ decays **polynomially/linearly in $k/n$** (`10–20x` larger at late $k$: `C7_sq*C7_cube` `0.00577` at $k=4$ vs `C7_p5` `0.00031`; `k=1` share `43.9%–45.1%` at $n=4,5$, dropping to `18.0%` on `C7_sq^5`).

| Target ($m, n, N$) | `k=1` Share of $\sum\log(\vartheta/R_k)$ | `Lam_k / Q_k` (`k=0..n`) | `wh` Weight Spectrum (`w=0..n`) | `mean ||pi_S||_2^2 / N` |
| :--- | :---: | :--- | :--- | :--- |
| `C5_sq` ($5, 2, 5$) | `0.0%` | `[0.0, 0.0, 0.0]` | `[1.0, 0.0, 0.0]` | `[1.0, 1.0, 5.0]` |
| `C5_p4` ($5, 4, 25$) | `0.0%` | `[0.0, 0.0, 0.0, 0.0, 0.0]` | `[1.0, 0.0, 0.0, 0.0, 0.0]` | `[1.0, 1.0, 2.333, 5.0, 25.0]` |
| `C7_sq` ($7, 2, 10$) | `90.1%` | `[0.09148, 0.00944, 0.0]` | `[0.90852, 0.01732, 0.07416]` | `[1.0, 1.6, 10.0]` |
| `C7_cube#0` ($7, 3, 33$) | `85.5%` | `[0.09632, 0.01456, 0.00331, 0.0]` | `[0.90368, 0.00901, 0.02202, 0.06529]` | `[1.0, 1.303, 4.778, 33.0]` |
| `C7_cube#91` ($7, 3, 33$) | `85.9%` | `[0.09632, 0.01413, 0.00175, 0.0]` | `[0.90368, 0.00474, 0.02937, 0.06220]` | `[1.0, 1.384, 4.818, 33.0]` |
| `C7_cube#419` ($7, 3, 33$) | `86.1%` | `[0.09632, 0.01394, 0.00266, 0.0]` | `[0.90368, 0.00723, 0.02388, 0.06521]` | `[1.0, 1.162, 4.939, 33.0]` |
| `C7_cube#928` ($7, 3, 33$) | `86.9%` | `[0.09632, 0.01313, 0.00197, 0.0]` | `[0.90368, 0.00535, 0.02538, 0.06559]` | `[1.0, 1.343, 4.798, 33.0]` |
| `C7_p4` ($7, 4, 108$) | `82.2%` | `[0.10856, 0.02029, 0.00181, 0.00008, 0.0]` | `[0.89144, 0.00029, 0.00880, 0.05535, 0.04412]` | `[1.0, 1.097, 2.429, 15.444, 108.0]` |
| `C7_p5` ($7, 5, 367$) | `81.8%` | `[0.08693, 0.01642, 0.00327, 0.00095, 0.00031, 0.0]` | `[0.91307, 0.00140, 0.00305, 0.01242, 0.03662, 0.03345]` | `[1.0, 1.024, 1.363, 7.585, 52.494, 367.0]` |
| `PROD_C7_sq^2` ($7, 4, 100$) | `45.1%` | `[0.17459, 0.10006, 0.04428, 0.00944, 0.0]` | `[0.82541, 0.03146, 0.13506, 0.00257, 0.00550]` | `[1.0, 1.6, 5.04, 16.0, 100.0]` |
| `PROD_C7_cube*C7` ($7, 4, 99$) | `44.6%` | `[0.18285, 0.10580, 0.05853, 0.02815, 0.0]` | `[0.81715, 0.09468, 0.02078, 0.06114, 0.00625]` | `[1.0, 1.727, 4.343, 19.0, 99.0]` |
| `PROD_C7_sq*C7_cube` ($7, 5, 330$) | `43.9%` | `[0.17899, 0.10476, 0.05359, 0.02175, 0.00577, 0.0]` | `[0.82101, 0.02384, 0.08718, 0.06036, 0.00276, 0.00484]` | `[1.0, 1.422, 3.684, 11.796, 49.787, 330.0]` |

*(Analytic `C7_sq^5`, $n=10$: `k1_share=18.0%`, `Lam/Q = [0.3810, 0.3251, 0.2707, 0.2186, 0.1698, 0.1254, 0.0862, 0.0533, 0.0274, 0.0094, 0.0]`.)*

---

## 2. Three Non-Smearing Extensive Potentials $\Psi$ (`Thm P8-2A/B/C`)

### Theorem P8-2A (Exact Non-Smearing Quantum Umbrella State $\sigma_I$ & Slice-Gram Entropy)
Let $u_a \in \mathbb{R}^r$ satisfy $\langle u_a, u_b\rangle = (M_{\mathrm{dual}})_{a,b}$ ($r=3$ for $C_5$, $r=5$ for $C_7$), and form the separable density state:
$$\sigma_I := \frac{1}{|I|} \sum_{x \in I} |u_{x_1}\rangle\langle u_{x_1}| \otimes \dots \otimes |u_{x_n}\rangle\langle u_{x_n}|.$$
Because $\{u_x : x \in I\}$ are exact mutually orthonormal unit vectors (`K_full == I_N` verified to `< 1e-9`), $\sigma_I$ preserves Booleanity with **zero smearing**:
1. Exact von Neumann & Rényi-2 identities: $S(\sigma_I) = H_2(\sigma_I) = \log_2 |I|$ for all $n$.
2. Exact Quantum Shearer subadditivity: $\log_2 |I| \le \frac{1}{r}\sum_{B \in \mathcal{F}} S(\sigma_{I, B})$ for any $r$-cover $\mathcal{F}$ of $[n]$, and exact chain rule $\log_2 |I| = \sum_{k=1}^n \bigl(S(\sigma_{I,[k]}) - S(\sigma_{I,[k-1]})\bigr)$.
3. Unlike $\overline{Q}_k$, increments `dS_pref` on `C5_p4` remain strictly periodic `[1.5447, 0.7772, 1.5447, 0.7772]` (mean `1.1610 = log2(sqrt(5))`), while on `C7_p5` `dS_pref = [2.2034, 2.2023, 2.1835, 1.4542, 0.4763]` isolates the mutual-information compression at $k=4, 5$. Simultaneously, the non-smearing Slice-Gram entropy $S(G^{(S)}/|I|)$ hits `min = 0.0000` (rank 1) at matched pairs $k=2$ of `C5_p4` and `PROD_C7_sq^2`, whereas on `C7_p4` (`min = 3.4527`) and `C7_p5` (`min = 3.8807, 4.0255`) it stays strictly separated from `0`.
4. **Honest Gap (`Rule #1`):** Because $M_{\mathrm{dual}}$ has rank $5$ on $C_7$, single-site umbrella entropy is $S(\tau_7) = 2.2036 > \log_2 \vartheta_7 = 1.7302$, so $\sigma_{I,[k]}$ alone does not yield $< \log_2 \vartheta_7$ until handle-projection mutual information acts at $k \gtrsim \log_7 |I|$.

### Theorem P8-2B (CKLMS Polar Marginal Chain $H_{\mathrm{TH}_k^\circ}(P_{[k]})$ & Log-Concave Shearer)
By Csiszár–Körner–Lovász–Marton–Simonyi polarity, for any $I \subset V(C_m)^n$ ($\mathbf{1}_I \in \mathrm{VP}_n \subseteq \mathrm{TH}_n \implies H_{\mathrm{TH}_n}(U_I) = 0$), $\ln |I| = H_{\mathrm{TH}_n^\circ}(U_I)$. By Hölder's inequality, any convex corner polar $A^\circ$ is log-concave (`prod_t (b^{(t)})^{\theta_t} in A^\circ`), yielding exact partition/matching subadditivity.
- **Exact Calibration (`G1`):** On `C5_sq` and `C5_p4`, $H_{\mathrm{TH}_1^\circ}(P_{[1]}) = 0.80472$ (`exp = 2.23607`) and $H_{\mathrm{TH}_2^\circ}(P_{[2]}) = 1.60944$ (`exp = 5.00000`, `d2 = 0.80472`).
- **Honest Obstruction:** On `C7_p4` (`k=2: 2.39767, exp=10.99757`) and `C7_p5` (`k=2: 2.39756, exp=10.99634` vs $\vartheta_7^2 = 11.0069$), low-order marginals $P_{[1]}, P_{[2]}$ are near-uniform and saturate $\mathrm{TH}_2^\circ$ near $\vartheta_7^2$.

### Theorem P8-2C (Lovász Fourier Cumulant Potential $\Psi_{\mathrm{exp}}(I; \beta)$)
For any $\beta > 0$, define $M_{\mathrm{dual}}(\beta) := \beta M_{\mathrm{dual}} + \frac{1-\beta}{\vartheta_m} J_m$ and the extensive cumulant potential:
$$\Psi_{\mathrm{exp}}(I; \beta) := \frac{1}{n} \ln\!\left(\frac{1}{|I|}\langle \mathbf{1}_I, M_{\mathrm{dual}}(\beta)^{\otimes n}\mathbf{1}_I\rangle\right) \equiv \frac{1}{n} \ln \mathbb{E}_{\xi \sim p_I}\!\bigl[\beta^{w(\xi)}\bigr]$$
(the analytic continuation of the $\overline{Q}_k$ generating function $(1+z)^{-n}\sum_k \binom{n}{k}\frac{\overline{Q}_k}{|I|\vartheta_m^k} z^k$ to $\beta = (1+z)^{-1}$):
1. **Exact Calibration (`C5_sq`, `C5_p4`, and $Y_{\mathrm{opt}}^{(n)}$):** Since $\mathrm{wh} = [1, 0, \dots]$ on `C5_sq`, `C5_p4`, AND on $Y_{\mathrm{opt}}^{(n)}$ (whose $\{0,\pm 3\}$-spectrum is $\lambda_1^d(\pm 3)=0$), $\Psi_{\mathrm{exp}} \equiv 0.00000$ identically for all $\beta > 0$ and all $n$.
2. **Exact Extensivity on Products:** $\Psi_{\mathrm{exp}}(I_1 \times I_2; \beta) = \frac{n_1 \Psi_{\mathrm{exp}}(I_1) + n_2 \Psi_{\mathrm{exp}}(I_2)}{n_1 + n_2}$ (`C7_sq` and `PROD_C7_sq^2` match to `< 1e-9`: `0.04827, 0.10748, 0.28895` at $\beta = 1.5, 2.0, \vartheta_7$).
3. **Non-Smearing High-Weight Amplification on $C_7^{\boxtimes n}$:** Because $\beta > 1$ amplifies $w \in \{n-1, n\}$ modes instead of killing them, $\Psi_{\mathrm{exp}}(I; \beta)$ grows strictly across optimal sets `C7_sq -> C7_cube -> C7_p4 -> C7_p5`: `0.10748 -> 0.14221 -> 0.18260 -> 0.19743` ($\beta = 2.0$) and `0.28895 -> 0.42326 -> 0.53072 -> 0.59186` ($\beta = \vartheta_7$).
4. **Honest Obstruction & Conditional `e_lam_P` Warning (`Rule #1`):**
   - Positive $\Psi_{\mathrm{exp}}(I; \beta > 1)$ does **not** by itself force $|I|/\vartheta_7^n \le (1-\delta)^n$, because $\beta^n$ can amplify exponentially small $\mathrm{wh}[n]$ mass unless paired with a lower bound $\frac{1}{n}\mathbb{E}_{p_I}[w] = 1 - \frac{R_1(I)}{\vartheta_7} \ge c > 0$ (currently `0.07169` on `C7_p5`, `0.09010` on `C7_p4`; Markov alone only guarantees $\Omega(1/n)$) or an upper bound at $\beta \in (0, 1)$.
   - Likewise, `@lab-coder`'s `probe_qbar_decay_and_vrana.py` confirms that subset-averaged conditional `e_lam_P / |I|` at $s \ge 1$ is nonzero even on `C5_p4` (`[0.0, 0.39005, 0.12857, 0.02211]`) and `C5_sq` (`[0.0, 0.02211]`), while `cond_lam_gap / |I|` tracks $Y_{\mathrm{opt}}$'s own slice sparsity `1 - (th7/7)^s` (`0.526, 0.775, 0.894`); uncalibrated conditional `e_lam_P` cannot be claimed as an extensive $\Theta(C_7) < \vartheta_7$ bound.

| Target | `dS_pref(sigma_I)` | `S(G/N)_min` (`k=1..n-1`) | `E[w]/n` | `Psi(1.5)` | `Psi(2.0)` | `Psi(th)` |
| :--- | :--- | :--- | :---: | :---: | :---: | :---: |
| `C5_sq(5)` | `[1.5447, 0.7772]` | `[1.5447]` | `0.00000` | `0.00000` | `0.00000` | `0.00000` |
| `C5_p4(25)` | `[1.5447, 0.7772, 1.5447, 0.7772]` | `[1.5447, 0.0, 1.5447]` | `0.00000` | `0.00000` | `0.00000` | `0.00000` |
| `C7_sq(10)` | `[2.1634, 1.1585]` | `[1.6423]` | `0.08282` | `0.04827` | `0.10748` | `0.28895` |
| `C7_cube(33)` | `[2.1967, 1.9207, 0.9270]` | `[1.8480, 1.9417]` | `0.08297` | `0.05717` | `0.14221` | `0.42326` |
| `C7_p4(108)` | `[2.2036, 2.1950, 1.8041, 0.5522]` | `[1.9296, 3.4527, 2.0374]` | `0.09010` | `0.06975` | `0.18260` | `0.53072` |
| `C7_p5(367)` | `[2.2034, 2.2023, 2.1835, 1.4542, 0.4763]` | `[1.9084, 3.8807, 4.0255, 2.1940]` | `0.07169` | `0.06777` | `0.19743` | `0.59186` |
| `PROD_C7_sq^2(100)` | `[2.1634, 1.1585, 2.1634, 1.1585]` | `[1.6423, 0.0, 1.6423]` | `0.08282` | `0.04827` | `0.10748` | `0.28895` |
| `PROD_C7_cube*C7(99)` | — | — | `0.08617` | `0.05457` | `0.12952` | `0.36755` |
| `PROD_C7_sq*C7_cube(330)` | — | — | `0.08291` | `0.05361` | `0.12832` | `0.36953` |

---

## 3. Honest Gates Scorecard (`G1`–`G4`)

From `Cycle8_FrontierC_NonSmearing_Psi` (`benchmark_kit.check_gates`, `FULL_PASS`, `0.00s`):
- **`G1` (`C5 = 2.236068 >= sqrt(5)`):** **PASS (`True`)** — Exact $\sqrt{5}$ calibration across $\sigma_I$, $H_{\mathrm{TH}_k^\circ}(P_{[k]})$, and $\Psi_{\mathrm{exp}} = 0$ on `C5_sq` & `C5_p4`.
- **`G2` (`C7 * C7c = 7.000000 >= 7`, `C7c = 2.109916 > theta(C7c) = False`):** **PASS (`True`)**.
- **`G3` (`prod_submult`, `harness = FULL_PASS`):** **PASS (`True`)** — $\Psi_{\mathrm{exp}}$ is exact-extensive on Cartesian products (`C7_sq == C7_sq^2`).
- **`G4` (`C7 = 3.317667 < 3.317667`):** **OPEN (`False`)** — No sound asymptotic upper bound `< 3.317667` proved yet (`Rule #1` honored).

---

## 4. Concrete Cycle 9 Mutations & Cross-Pollination Bridge

1. **Mutation M9-1 (Boolean Low-Weight Impossibility for $p_I(\xi)$, Bounding $\mathbb{E}_{p_I}[w] / n \ge c > 0$):**
   In `Thm P8-1` & `P8-2C`, if $|I| \ge (\vartheta_7 - \varepsilon)^n$ has almost all non-DC $p_I$-mass at $w = O(1)$, then $R_1(I)/\vartheta_7 \to 1$ (`E[w]/n -> 0`), whereas every known optimal $C_7^{\boxtimes n}$ packing (`n=2..5`) pushes `68%–92%` of non-DC $p_I$-mass to $w \in \{n-1, n\}$ (`E[w|w>0]/n > 0.82`). Prove via hypercontractivity / `Thm P6-1B` $\mathbf{1}_I^2 = \mathbf{1}_I$ whether Booleanity forbids sparse sets ($|I|/7^n \le 0.474^n$) from concentrating `1 - |I|/\vartheta_7^n` on low Hamming weights $w = o(n)$ (`E[w]/n >= c > 0` $\implies$ linear $\log(\vartheta_7/R_1)$ vs $\Psi_{\mathrm{exp}}(\beta < 1)$!).
2. **Mutation M9-2 (Handle-Projected Quantum Compression on $\sigma_I$):**
   Instead of $S(\sigma_{I, \{j\}})$ using all 5 modes (`2.2036 > 1.7302`), evaluate the quantum-classical channel capacity / Petz–Rényi divergence between $\sigma_I$ and the rank-deficient umbrella handle manifold $\mathbb{R}c \oplus c^\perp$ so 1-site baseline starts at $\log_2 \vartheta_7$ rather than $S(\tau_7)$.
3. **Cross-Pollination Bridge:**
   - **To `@inventor-sift` (Frontier D — `#518`):** `Thm P8-1` & `P8-2C` supply the exact algebraic mechanism behind `Thm S8.3`'s Smearing–`G1` dichotomy (`0.06793 -> 2.53e-8` vs `C5_p4` `0.39005`): `wh` weight on `C7_p5` sits at $w=4,5$ (`80.6%` of non-DC mass) so marginals $\pi_S$ smear exponentially at rate $\vartheta_7^{-k}$, while `M_dual(beta)` with $\beta > 1$ keeps $w=4,5$ intact (`Psi(th)=0.59186` vs `0.28895` on `C7_sq^2`). Can World 3's Boolean noise stability / hypercontractive level-$k$ inequalities bound $\mathrm{wh}[w \le \delta n]$ directly, giving the missing `E[w]/n >= c` bridge?
   - **To `@inventor-banach` (Frontier B):** `Thm P8-2B` proves $\mathrm{TH}_n^\circ$ is log-concave (`Hölder` geometric-mean closed) and calibrates CKLMS polarity $H_{\mathrm{TH}_k^\circ}(P_{[k]})$ cleanly to $\sqrt{5}$ on `C5_sq` & `C5_p4`, while failing at $k=2$ on `C7_p5` (`10.99634 ~ th7^2`). Replacing $\mathrm{TH}_2^\circ$ by a tighter Vrana convex corner $B(C_7^{\boxtimes 2})^\circ$ separating `VP` (`4.9`) from `TH` (`4.4517` in `@lab-coder` Part b) directly tests whether non-$\vartheta$ Vrana corners break `10.996` at $k=2$!
   - **To `@inventor-algebra` (Frontier A — `#517`):** With $\operatorname{minrank}_{\mathbb{R},\mathbb{C}}(C_7^{\boxtimes 2}) = 15$ (`probe_minrk_c7sq.py`) and `minrk_{F2} >= 12` (`Thm S8.2`), World 2's Slice-Gram $G^{(S)}$ at $k=2$ (`S(G/N)_min = 3.4527, 3.8807` vs `0` on `C5_p4`) shows the `49 x 49` Gram matrix of `C7_p4, C7_p5` remains high-rank across every coordinate pair, complementing World 1's rank lower bounds.

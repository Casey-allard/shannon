# Coupled Boolean $(\sigma, S = B_d \sigma)$ 3-Wave FFT & Adversary Stress-Test Report

**Scripts & Artifacts:**
- [`expA1_coupled_sigma_S_3wave.py`](file:///home/callard/shannon/research/04_specialized_attacks/boolean_3wave_attack/coupled_3wave/expA1_coupled_sigma_S_3wave.py) $\to$ [`expA1_out.json`](file:///home/callard/shannon/research/04_specialized_attacks/boolean_3wave_attack/coupled_3wave/expA1_out.json)
- [`expA2_adversary_stress_test.py`](file:///home/callard/shannon/research/04_specialized_attacks/boolean_3wave_attack/coupled_3wave/expA2_adversary_stress_test.py) $\to$ [`expA2_out.json`](file:///home/callard/shannon/research/04_specialized_attacks/boolean_3wave_attack/coupled_3wave/expA2_out.json)

---

## 1. Exact Mathematical Setup & Verification

For $G = C_n^{\boxtimes d}$ ($n \in \{5, 7\}$, $N = n^d$) and an independent set $I \subset \mathbb{Z}_n^d$ of size $M = |I|$:
- $\sigma = \mathbf{1}_I \in \{0, 1\}^{\mathbb{Z}_n^d}$ and $S = B_d * \sigma = \mathbf{1}_{\{0,1\}^d} * \sigma$.
- **Exact Independence Equivalence:** $I$ is independent in $C_n^{\boxtimes d}$ iff $S(x) \in \{0, 1\}$ everywhere (verified in exact integer arithmetic on all 12 witnesses, 0 edges, $\sum S = 2^d M$, void $V = 1 - S \in \{0, 1\}$).
- **Lovász Pass-Band $B_n$ vs Stop-Band $T_n$:** $q(k) = \prod_{j=1}^d \left(1 + \frac{\cos(2\pi k_j / n)}{\cos(\pi/n)}\right)$ vanishes iff $n_{\mathrm{high}}(k) \ge 1$ ($k_j \in \{\pm 2\}$ for $n=5$; $k_j \in \{\pm 3\}$ for $n=7$). Pass-band deficit: $R_d / q(0) = \frac{1}{M^2 q(0)} \sum_{k \in B^*} q(k) |\widehat{\sigma}(k)|^2 = \vartheta(C_n)^d / M - 1$.
- **Exact Boolean 3-Wave Identity on $B^* = B_n \setminus \{0\}$:** For $f \in \{\sigma, S\}$ with $\rho_f = \mathbb{E}[f]$,
  $$(1 - 2\rho_f)\widehat{f}(k) \equiv W_{3\mathrm{wave}}(f)(k) + C_{\mathrm{cross}}(f)(k) + Q_{BB}(f)(k), \qquad \forall k \in B^*,$$
  where $W_{3\mathrm{wave}} = \frac{1}{N}(\widehat{f}_T * \widehat{f}_T)$, $C_{\mathrm{cross}} = \frac{2}{N}(\widehat{f}_{B^*} * \widehat{f}_T)$, $Q_{BB} = \frac{1}{N}(\widehat{f}_{B^*} * \widehat{f}_{B^*})$.
- **Exact Hard-Core 3-Wave Annihilation Identity:** Because $\sigma^2 = \sigma$ and $S^2 = S$ hold simultaneously,
  $$\widehat{S^2}(k) - \widehat{B_d}(k)\widehat{\sigma^2}(k) = 0 \iff \frac{1}{N} \sum_{k_1 + k_2 = k} \left(K_3(k_1, k_2) - 1\right)\widehat{\sigma}(k_1)\widehat{\sigma}(k_2) = 0, \qquad K_3(k_1, k_2) = \frac{\widehat{B_d}(k_1)\widehat{B_d}(k_2)}{\widehat{B_d}(k_1 + k_2)}.$$

> **Note on $C_5^5$:** The subgroup $\langle (2,2,2,2,2) \rangle \subset \mathbb{Z}_5^5$ is **not** an independent set in $C_5^5$ because $2\cdot(2,2,2,2,2) \equiv (4,4,4,4,4) \sim (0,0,0,0,0)$. We therefore use the exact verified 0-edge witness $C_5^5(50) = I_5 \times I_5 \times \{0, 2\}$ (asserting `S in {0, 1}`).

---

## 2. Experiment A1: Coupled $(\sigma, S)$ 3-Wave FFT Table

All 12 witnesses verified `hc_real_err` $\in [2.0\times 10^{-17}, 7.9\times 10^{-17}]$, `bool_3wave_id_err` $< 10^{-15}$, and direct $O(N^2)$ Fourier `K_3 - 1` check on $d=2,3$ $\le 3.18\times 10^{-14}$.

| Witness | $M$ | $\vartheta^d/M$ | $S_{\mathrm{fill}}$ | $\sigma$: $R_d/q_0$ | $\sigma$: $W_q/q_0$ | $\sigma$: $\cos(W,C)$ | $\sigma$: $\frac{\|W+C\|_2}{\|W\|_2}$ | $S$: $W_q/q_0$ | $S$: $\cos(W,C)$ | $S$: $\frac{\|W+C\|_2}{\|W\|_2}$ | $E(\sigma)/M^3$ | $E(S)/|S|^3$ | $E(V)/|V|^3$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $C_5^2$ | 5 | 1.00000 | 0.8000 | 0.00000 | 0.00000 | 0.0000 | 0.0000 | 0.00000 | 0.0000 | 0.0000 | 1.00000 | 0.81250 | 1.00000 |
| $C_5^3$ | 10 | 1.11803 | 0.6400 | 0.11803 | 0.11093 | $-1.0000$ | 0.8665 | 0.00012 | $-1.0000$ | 7.0000 | 0.75000 | 0.66016 | 0.47325 |
| $C_5^4$ | 25 | 1.00000 | 0.6400 | 0.00000 | 0.00000 | 0.0000 | 0.0000 | 0.00000 | 0.0000 | 0.0000 | 1.00000 | 0.66016 | 0.47325 |
| $C_5^5$ ($50$) | 50 | 1.11803 | 0.5120 | 0.11803 | 0.11660 | $-1.0000$ | 0.9740 | 0.00416 | $-1.0000$ | 0.1034 | 0.75000 | 0.53638 | 0.51615 |
| $C_7^2$ | 10 | 1.10069 | 0.8163 | 0.10069 | 0.09392 | $-0.5985$ | 0.8028 | 0.00162 | $+0.4389$ | 2.6465 | 0.47000 | 0.81838 | 0.36351 |
| $C_7^3$ | 33 | 1.10658 | 0.7697 | 0.10658 | 0.08585 | $-0.1394$ | 1.0004 | 0.00156 | $+0.3922$ | 1.7654 | 0.22843 | 0.77074 | 0.26972 |
| $C_7^4$ | 108 | 1.12178 | 0.7197 | 0.12178 | 0.09485 | $+0.3862$ | 1.0828 | 0.00098 | $+0.2392$ | 1.8792 | 0.19844 | 0.72113 | 0.30448 |
| $C_7^5$ | 367 | 1.09521 | 0.6988 | 0.09521 | 0.07443 | $+0.7623$ | 1.0999 | 0.00049 | $+0.0419$ | 1.4465 | 0.13502 | 0.69986 | 0.31497 |
| $C_7^6$ | 1,109 | 1.20245 | 0.6033 | 0.20245 | 0.17757 | $+0.6391$ | 1.0765 | 0.00147 | $-0.3251$ | 1.4099 | 0.04041 | 0.60483 | 0.40216 |
| $C_7^7$ | 3,686 | 1.20026 | 0.5729 | 0.20026 | 0.18756 | $+0.6327$ | 1.0362 | 0.00129 | $-0.3022$ | 1.5474 | 0.03737 | 0.57450 | 0.43097 |
| $C_7^7/\mathbb{Z}_7$ | 3,426 | 1.29135 | 0.5325 | 0.29135 | 0.26213 | $+0.6993$ | 1.0700 | 0.00099 | $-0.3274$ | 1.3240 | 0.00643 | 0.53270 | 0.46781 |
| $C_7^7$ chiral | 3,430 | 1.28984 | 0.5331 | 0.28984 | 0.24995 | $+0.8389$ | 1.0781 | 0.00058 | $-0.4397$ | 1.4107 | 0.24404 | 0.54117 | 0.47888 |

**Key Structural Findings (Exp A1):**
1. **Constructive $W + C$ Amplification in $\sigma$-space:** For $d \ge 4$ on $C_7^d$, $\cos(W_{3\mathrm{wave}}(\sigma), C_{\mathrm{cross}}(\sigma))$ is **strongly positive** ($+0.386$ to $+0.839$), with $\|W+C\|_2 / \|W\|_2 \in [1.036, 1.100]$ and $W_q(\sigma)/q_0$ accounting for **78%–94%** of the entire Lovász deficit $R_d/q_0$. The cross-term does *not* cancel $W_{3\mathrm{wave}}(\sigma)$ — it amplifies it.
2. **Box-Filter Suppression & Sign Flip in $S$-space:** In $S$-space, $W_q(S)/q_0$ is tiny ($5\times 10^{-4}$ to $1.6\times 10^{-3}$), and $\cos(W, C)$ flips from positive ($d \le 5$) to negative ($-0.30$ to $-0.44$ at $d = 6, 7$).
3. **Additive Energy Dichotomy:** $E(S)/|S|^3 \approx S_{\mathrm{fill}}$ and $E(V)/|V|^3 \approx V_{\mathrm{fill}}$ (pseudorandom to 2–3 decimal places), whereas $E(\sigma)/M^3$ is $8\times$–$59\times$ above random density $M/7^d$ ($0.24404$ for the multi-fiber chiral $3,430$ witness!).

---

## 3. Exact $n_3$-Shell-Pair $(m_1, m_2) \to 0$ Fusion Matrices (Mod-7 Off-Diagonal Dominance)

Because mod 7, $5/7$ of coordinate shifts destroy $\pm 3$, off-diagonal shell pairs $(m_1 \neq m_2)$ fuse directly into $B_7 \setminus \{0\}$. Below are the exact unordered-pair energy shares ($\|c_{m_1,m_2} W^{(m_1,m_2)}\|_2^2$, where $c=1$ on diagonal, $c=2$ off-diagonal) and shell-pair coherence $\mathcal{C} = \|W_{3\mathrm{wave}}\|_2^2 / \sum_{m_1 \le m_2} \|c_{m_1,m_2} W^{(m_1,m_2)}\|_2^2$:

| Witness | $\sigma$ Diag % | $\sigma$ Off-Diag % | $\sigma$ Coherence $\mathcal{C}$ | $S$ Diag % | $S$ Off-Diag % | $S$ Coherence $\mathcal{C}$ |
|---|---:|---:|---:|---:|---:|---:|
| $C_7^2$ (10) | 95.3% | 4.7% | 0.913 | 99.4% | 0.6% | 0.982 |
| $C_7^3$ (33) | 62.9% | 37.1% | 1.290 | 96.3% | 3.7% | 0.907 |
| $C_7^4$ (108) | 58.9% | 41.1% | 2.058 | 94.1% | 5.9% | 0.852 |
| $C_7^5$ (367) | 40.6% | **59.4%** | 2.989 | 93.2% | 6.8% | 0.812 |
| $C_7^6$ (1,109) | 38.0% | **62.0%** | 4.930 | 84.7% | 15.3% | 0.761 |
| $C_7^7$ (3,686) | 42.6% | **57.4%** | 5.009 | 86.1% | 13.9% | 0.710 |
| $C_7^7/\mathbb{Z}_7$ (3,426) | 29.8% | **70.2%** | 6.362 | 87.1% | 12.9% | 0.985 |
| $C_7^7$ chiral (3,430) | 25.5% | **74.5%** | **7.544** | 80.6% | 19.4% | 1.208 |

- **$\sigma$-space off-diagonal dominance & constructive interference:** By $d = 5$, the single off-diagonal pair $(1, 2)$ alone carries **50.7%** of unordered pairwise energy (vs 34.7% for $(1,1)$). At $d = 7$ (`3686`), $(2,2) = 27.8\%$, $(2,3) = 27.3\%$, $(1,2) = 19.4\%$, $(1,1) = 9.6\%$; for `3430` chiral, off-diagonal pairs carry **74.5%** and interfere constructively with $\mathcal{C} = 7.544\times$!
- **$S$-space low-shell concentration:** Because $|\widehat{B_d}(k)| \propto (0.445)^{n_3(k)}$, pairs $(1,1) + (1,2)$ carry **98.5%–99.8%** of all $W_{3\mathrm{wave}}(S)$ energy even at $d = 7$ (`3686`: $(1,1) = 84.8\%$, $(1,2) = 13.7\%$; `3430`: $(1,1) = 80.0\%$, $(1,2) = 18.9\%$).

---

## 4. Experiment A2: Adversary Stress-Test Results

### 4.1 Classical & Algebraic Adversaries (1, 2, 3)

| Adversary | $d$ | $M$ | $R_d/q_0$ | $\min(\sigma)$ | $\max(S)$ | $\frac{|\|\sigma\|_2^2 - M|}{M}$ | $\frac{|\|S\|_2^2 - 2^d M|}{2^d M}$ | Hard-Core Real Viol | Hard-Core $K_3 - 1$ Viol | Primary Failure Mode |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 1. Flat $\vartheta^d/7^d$ | 2..7 | $\vartheta^d$ | 0 | $>0$ | $<1$ | $0.775 \to 0.995$ | $0.101 \to 0.312$ | $0.606 \to 0.469$ | $>0$ | Boolean $L^2$ Parseval ($\sigma, S$) |
| 2. $H_3 = (1,2,3)^\perp$ | 3 | 49 | 0 | 0 | **2** | 0 | 0.25000 | 0.2857 | **98.0** | $S \notin \{0,1\}$, $K_3 - 1$ |
| 2. $H_4 = (1,2,3,1)^\perp$ | 4 | 343 | 0 | 0 | **3** | 0 | 1.37500 | 3.1429 | **1,372.0** | $S \notin \{0,1\}$, $K_3 - 1$ ($14\times$) |
| 2. $H_5 = (1,2,3,1,2)^\perp$ | 5 | 2,401 | 0 | 0 | **5** | 0 | 3.62500 | 16.5714 | **19,208.0** | $S \notin \{0,1\}$, $K_3 - 1$ ($14\times$) |
| 3. Stage 15 $S_3$ | 3 | 36.75 | 0 | **$-0.750$** | 1 | **0.25000** | $3.9\times 10^{-16}$ | 0.2143 | **73.50** | $\sigma \not\ge 0$ (`neg_mass = 36.75`), $\sigma^2 \neq \sigma$ |
| 3. Stage 15 $S_3^{\otimes 2}$ | 6 | 1350.56 | 0 | **$-0.188$** | 1 | **0.56250** | $3.4\times 10^{-16}$ | 0.4133 | **2,926.22** | $\sigma \not\ge 0$ (`neg_mass = 5402.25`), $\sigma^2 \neq \sigma$ |

### 4.2 Adversary 4: Continuous Band-Limited Phase-Retrieval (Multi-Start L-BFGS-B, Exact Analytic FFT Gradients)

#### Test 2A (Exact Zero Pass-Band + $L^2$ Norms + Coupled 3-Wave Vanishing ONLY — NO Pointwise $\sigma \ge 0$)

| Target | DOF $|T_n^d|$ | Eqns $2 + |B^*|$ | Best Loss $L_{2A}$ | Median Loss | $\|\sigma\|_2^2$ rel err | $\|S\|_2^2$ rel err | $\min(\sigma)$ | $\max(S)$ | Verdict |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| $C_5^2$ ($M=5$) | 16 | 10 | $7.44\times 10^{-16}$ | $3.81\times 10^{-5}$ | $6.3\times 10^{-10}$ | $1.6\times 10^{-10}$ | $-0.510$ | 1.510 | Feasible |
| $C_7^2$ ($M=\vartheta^2$) | 24 | 26 | $3.25\times 10^{-5}$ | $6.90\times 10^{-5}$ | $8.1\times 10^{-5}$ | $9.4\times 10^{-4}$ | $-0.490$ | 1.464 | Slightly overdetermined |
| $C_7^3$ ($M=\vartheta^3$) | 218 | 126 | **$1.50\times 10^{-7}$** | $3.07\times 10^{-7}$ | $2.2\times 10^{-7}$ | $1.9\times 10^{-6}$ | $-0.595$ | 1.559 | **UNDERDETERMINED (signed sol!)** |
| $C_7^4$ ($M=\vartheta^4$) | 1,776 | 626 | **$4.63\times 10^{-10}$** | $9.30\times 10^{-10}$ | $1.5\times 10^{-7}$ | $7.5\times 10^{-7}$ | $-0.459$ | 1.783 | **UNDERDETERMINED (signed sol!)** |

**Critical Insight (Test 2A):** Because $|T_7^d| = 7^d - 5^d$ outgrows $2 + |B_7^d \setminus \{0\}| = 5^d + 1$ exponentially for $d \ge 3$, pure Fourier zero-pass-band + Boolean $L^2$ norms + coupled 3-wave vanishing **without pointwise nonnegativity ($\sigma \ge 0, 0 \le S \le 1$)** admits signed real solutions ($L_{2A} = 4.63\times 10^{-10}$ at $d=4$ with $\min(\sigma) = -0.46, \max(S) = 1.78$). **Pointwise positivity is strictly necessary.**

#### Test 2B-(i) (Adding Pointwise $\sigma \ge 0$ and $0 \le B_d \sigma \le 1$, Exact Zero Pass-Band)

| Target | Best Loss $L_{2B}$ | Median Loss | $\|\sigma\|_2^2$ rel err | $\|S\|_2^2$ rel err | $\|W_3(\sigma)\|_2$ | $\|W_3(S)\|_2$ | $\min(\sigma)$ | $\max(S)$ | Verdict |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| **$C_5^2$ ($M=5$) CAL** | **$5.39\times 10^{-18}$** | $2.88\times 10^{-16}$ | $4.5\times 10^{-10}$ | $1.1\times 10^{-10}$ | $1.8\times 10^{-8}$ | $2.4\times 10^{-8}$ | $-0.0000$ | 1.0000 | **EXACT $I_5$ ($<10^{-12}$ PASS)** |
| $C_7^2$ ($M=\vartheta^2$) | **$2.68\times 10^{-2}$** | $3.21\times 10^{-2}$ | $4.4\times 10^{-2}$ | $2.4\times 10^{-3}$ | 4.60 | 3.38 | $-0.084$ | 1.222 | **INFEASIBLE ($10^{15}\times$ gap)** |
| $C_7^3$ ($M=\vartheta^3$) | **$2.11\times 10^{-2}$** | $2.94\times 10^{-2}$ | $2.7\times 10^{-2}$ | $2.6\times 10^{-2}$ | 22.5 | 21.1 | $-0.089$ | 1.390 | **INFEASIBLE (NO DECAY)** |
| $C_7^4$ ($M=\vartheta^4$) | **$2.74\times 10^{-2}$** | $2.88\times 10^{-2}$ | $2.3\times 10^{-2}$ | $5.0\times 10^{-2}$ | 93.9 | 160.0 | $-0.077$ | 1.539 | **INFEASIBLE (GROWS at $d=4$!)** |

#### Test 2B-(ii) (Free Pass-Band Minimum Achievable $R_d/q(0)$ and $\eta_{\mathrm{eff}}(d) = (1 + R_d/q_0)^{1/d} - 1$)

| Target | $\lambda = 10$ ($R_d/q_0$, $\eta_{\mathrm{eff}}$) | $\lambda = 100$ ($R_d/q_0$, $\eta_{\mathrm{eff}}$) | $\lambda = 1000$ ($R_d/q_0$, $\eta_{\mathrm{eff}}$) | True Discrete Witness ($\alpha$, $R_d/q_0$, $\eta_{\mathrm{eff}}$) |
|---|---|---|---|---|
| $C_5^2$ ($M=5$) | 0.000000, 0.000000 | 0.000000, 0.000000 | **0.000000, 0.000000** | $\alpha=5$, 0.00000, 0.00000 |
| $C_7^2$ ($M=\vartheta^2$) | 0.043284, 0.021413 | 0.068910, 0.033881 | **0.071149, 0.034963** | $\alpha=10$, 0.10069, 0.04914 |
| $C_7^3$ ($M=\vartheta^3$) | 0.071004, 0.023129 | 0.091976, 0.029764 | **0.095030, 0.030723** | $\alpha=33$, 0.10658, 0.03433 |
| $C_7^4$ ($M=\vartheta^4$) | 0.096132, 0.023212 | 0.130101, 0.031049 | **0.133386, 0.031797** | $\alpha=108$, 0.12178, 0.02914 |

**Key Takeaway (Test 2B):**
1. Adding pointwise $(\sigma \ge 0, 0 \le B_d \sigma \le 1)$ completely kills the Test 2A signed adversary: zero-pass-band residual stays locked at $2.1\%\text{--}2.7\%$ across $d = 2, 3, 4$ (vs $5.39\times 10^{-18}$ on $C_5^2$).
2. Under free pass-band optimization ($\lambda = 1000$), the minimum achievable pass-band deficit grows steadily ($R_d/q_0 = 0.0711 \to 0.0950 \to 0.1334$) with a **non-decaying per-dimension effective gap $\eta_{\mathrm{eff}}(d) \approx 0.031\text{--}0.035$** across $d = 2 \to 3 \to 4$.
3. Moreover, note the exact algebraic collapse: any $\sigma \ge 0$ satisfying $0 \le B_d \sigma \le 1$ and $\|\sigma\|_2^2 = \sum \sigma$ automatically has $0 \le \sigma(x) \le S(x) \le 1$, hence $\sum \sigma(1-\sigma) = 0 \implies \sigma \in \{0, 1\}$, forcing $\sigma$ to be a genuine integer independent set. Any analytic upper bound that exploits the coupled $(\sigma, S)$ 3-wave system MUST therefore retain pointwise positivity ($\sigma \ge 0, S \le 1$) — pure $L^2$/spectral relaxations without positivity are provably bypassed by Test 2A's signed zero-pass-band solutions for $d \ge 3$.

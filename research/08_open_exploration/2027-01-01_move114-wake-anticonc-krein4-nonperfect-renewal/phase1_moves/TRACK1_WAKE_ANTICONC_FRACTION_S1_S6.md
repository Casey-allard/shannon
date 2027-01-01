# Move 114 Track 1 (`S1 <-> S6` Upper) — Wake-Fiber Anti-Concentration (`M113.T2.7`), Discrete $u_1$-Wake `(domain, subject, coordinate)` Difference Tracker, & Rational Fraction-Graph Continuity $E_{p_n/q_n} \to E_{7/3}$

**Campaign:** Move 114 (`2027-01-01_move114-wake-anticonc-krein4-nonperfect-renewal`) · **Baseline Commit:** `788a7a9cab02e480f1a69e13ec8349a13cbedc59`  
**Certified Corridor (UNCHANGED):** `3.258858884021` (`Move 101` Interpolated Ocean, `computer-assisted (exact arithmetic)`) `< Theta(C_7) <= vartheta(C_7) = 7*cos(pi/7)/(1+cos(pi/7)) = 3.3176672073940954` (`proved (Lean)`). Lean 4 lower: `3.258840066218353` (`ShannonC7/Main.lean`); `d = 700` `C23`: `3.2588407547461085`. Both `<` and `=` remain **open**.  
**Standalone Verifier:** [`checks/check_track1_wake_anticonc.py`](../checks/check_track1_wake_anticonc.py) $\to$ [`data/track1_wake_anticonc.json`](../data/track1_wake_anticonc.json) (`PASS` under strictly single-threaded `python3 -B -W error`, `N <= 500` dense `float64` cap, sparse word-tuple / coordinate $n$-D FFT / block-factored checks for `I_108`, `I_367`, `d6_1109`, `I10_sq`, `C5_4_KF`, `C5_tree5/7/9`, `C_9^{\boxtimes 3}`, and circulant LP + `CLARABEL` SDP for $E_{p_n/q_n}$; zero `sympy`/`ortools`/`multiprocessing`, `allow_nan=False`).  
**Cross-Family `agy` Council:** 1 isolated `mktemp -d` adversarial review round (`gemini-4-neon-low` $\times$ `claude-opus-5-5-low`, removed immediately after reading; zero raw transcripts in Git). Both models independently verified Proofs `M114.T1.1` and `M114.T1.2`, isolated the exact Dual Total Correlation (`DTC`) identity resolving the `SliceLoss` vs. $\Delta_{\mathrm{dec}}$ direction (`M114.T1.5`), and sharpened the two-sided $E_{7k/(3k)}$ and continuum $\mathbb{R}/(7/3)\mathbb{Z}$ proofs (`M114.T1.6`).

---

## 0. Prior-Art Diagnostic, Broken Assumption, & Implication to $\Theta(C_7)$

### 0.1 Prior-Art Queries (`atlas_query.py` & `archive_search.py`)
Ran before formulating proofs or experiments:
- `PYTHONDONTWRITEBYTECODE=1 python3 -B scripts/atlas_query.py --open-seams`
- `PYTHONDONTWRITEBYTECODE=1 python3 -B scripts/atlas_query.py --search "wake fiber-KL anti-concentration rational fraction graph"` and single-term queries `"wake"`, `"hypercontract"`, `"fraction"`, `"cumulant"`
- `PYTHONDONTWRITEBYTECODE=1 python3 -B scripts/archive_search.py "u1-wake Delta_dec psi_{u1} E_{7/3}"`, `"E_{p/q} E_{7/3} fraction graph"`, `"anti-concentration reverse hypercontractivity fiber"`, `"f_sharp g_unip4"`, `"Bucket 187"`

Hits reviewed: `Bucket 187` (Move 113 unanchored $X$-SL 3rd-cumulant & pointwise $e(t)$/Gaussian-cumulant $\Delta_{\mathrm{dec}}$ refutations), `Bucket 186` (`C=6` weak-wall vortex bound & global-lift/vortex-free traps), `Bucket 183` (`[1, s_2]` Motzkin–Straus collapse & fixed-order Parrilo SOS), `B100` (fixed local projections), and Bohman's fraction-graph notes (`docs/archive/7-Cycle_Shannon_Capacity_Formalization.md`).

- **Closed Bucket & Broken Hidden Assumption (One Sentence):** Breaks **`Bucket 187`** (which relied on continuous Gaussian 3rd-cumulant/MMSE proxies that vanished on `I_3` and crossed on `C5_2`/`C5_4_KF`) and **`B100`/`M113.T1.4`** local-only boundary analysis by directly analyzing discrete $u_1$-wake semigroup anti-concentration and Parseval Rényi-2 entropy $H_2^{\mathrm{fiber}}(I_n)$ of $\psi_{u_1}(Y) = ((I + u_1 A_{C_7})^{\otimes n}\mathbf{1}_{I_n})(Y)$, coupling a `(domain, subject, coordinate)` wake difference tracker via exact Dual Total Correlation (`DTC`) to $N_1 \cup N_2$, and probing rational fraction-graph continuity $E_{p_n/q_n} \to E_{7/3}$.

### 0.2 Exact Implication to $\Theta(C_7)$ (With Quantifiers)
- **Exact Asymptotic Equivalence (`M114.T1.1`):** For every $n \ge 1$ and every independent set $I_n \subseteq C_7^{\boxtimes n}$ with rate gap $g_n := \ln\vartheta_7 - \frac{1}{n}\ln|I_n| = V_{\mathrm{wake}}(I_n) + \Delta_{\mathrm{dec}}(I_n)$:
  $$H_2^{\mathrm{fiber}}(I_n) := -\frac{1}{n}\ln\mathbb{E}_{q_{u_1}}[\psi_{u_1}(Y)] \le \Delta_{\mathrm{dec}}(I_n) \le g_n \quad\text{and}\quad H_2^{\mathrm{fiber}}(I_n) \le g_n,$$
  with a converse $g_n > 0 \implies H_2^{\mathrm{fiber}}(I_n) \ge c(g_n) > 0$. Consequently:
  $$\Theta(C_7) < \vartheta_7 \;\Longleftrightarrow\; \liminf_{n\to\infty} \Delta_{\mathrm{dec}}(I_n^*) > 0 \;\Longleftrightarrow\; \liminf_{n\to\infty} H_2^{\mathrm{fiber}}(I_n^*) > 0$$
  along cardinality-optimal $\{0,1\}$ independent sets $I_n^* \subseteq C_7^{\boxtimes n}$.
- **What Breaks vs. What Remains Open:** Fixed-threshold anti-concentration $q_{u_1}(\psi_{u_1} \le 1 - \eta) \ge \rho$ (`f_sharp`), unconstrained $L^p \to L^2$ ($p>1$) hypercontractivity (`g_unip4`), and Galois norm alone (`5.494^{-2n}`) are all strictly **insufficient** to force $H_2^{\mathrm{fiber}} \ge c > 0$; similarly, high `SliceLoss` (`0.3054` on `I_367`) and `99.0%`–`99.5%` defect-touching mass only upper-bound $\Delta_{\mathrm{dec}}$ unless the causal correlation $\frac{1}{n}\mathrm{DTC}(X \mid Y)$ is bounded strictly below `SliceLoss`.

### 0.3 Executive Claims Table

| Claim ID | Rigor Label | Verified | Headline Finding |
|---|---|---|---|
| **`M114.T1.1`** | `proved (written proof, independently reviewed)` | `true` | **Spectral Parseval Equivalence & Gap-to-$H_2^{\mathrm{fiber}}$ Theorem:** $\mathbb{E}_{q_{u_1}}[\psi_{u_1}] = \mathbb{E}_{K \sim \pi_{\mathrm{IS}}}[\lambda_1^{w_1}\lambda_2^{w_2}] \le 1$ with $\pi_{\mathrm{IS}}(0) = e^{-n g_n}$; $H_2^{\mathrm{fiber}} \le \min(\Delta_{\mathrm{dec}}, g_n)$, $g_n > 0 \implies H_2^{\mathrm{fiber}} \ge c(g_n) > 0$, and Markov $\mathbb{P}_{q_{u_1}}(\psi_{u_1} \le 1-\eta) \ge 1 - \frac{e^{-n H_2^{\mathrm{fiber}}}}{1-\eta}$. |
| **`M114.T1.2`** | `proved (written proof, independently reviewed)` | `true` | **Galois Exact Non-Saturation on Boolean $\{0,1\}$ Sets:** $\sigma(u_1) = (2\cos(3\pi/7))^{-1} \approx 2.24698 > 1$ forces $\psi_{u_1}(y) \neq 1$ for every $y \notin I_n$, so $\{\psi_{u_1}=1\} = I_n$ and $q_{u_1}(\psi_{u_1}=1) = p_0^n \approx 0.47395^n \to 0$ (vs. $\psi_{u_1} \equiv 1$ on `C5_2`, `C5_4_KF`, `P13_2`, `P17_2`). |
| **`M114.T1.3`** | `refuted` | `true` | **Barrier Refutations (`f_sharp`, `g_unip4`, Hypercontractivity, Galois Norm):** `f_sharp` hits $q_{u_1}(\psi \le 0.95) \to 0.9999$ at $n=5$ with $\Delta_{\mathrm{dec}} = 0.1474/n \to 0$; $L^p \to L^2$ ($p>1$) hypercontractivity ($p_{\mathrm{crit}} \in [1.037, 1.315]$) fails against $p_0^{-n}$ and `g_unip4`; Galois norm gives only $|\psi-1| \ge 5.494^{-2n}$. Product family `I_3^a x I_10^b` preserves $H_2^{\mathrm{fiber}} \ge 0.026515$ while $\max\psi$ grows exponentially. |
| **`M114.T1.4`** | `computer-assisted (exact arithmetic)` | `true` | **Wake Anti-Concentration Census (`I_3..d6_1109`, Move 113 Witnesses, Controls):** Exact $n$-D FFT census (`N <= 500` dense cap): `I_3..d6_1109` maintain $\Delta_{\mathrm{dec}} \in [0.016901, 0.066684]$, $H_2^{\mathrm{fiber}} \in [0.015789, 0.040291]$, $q_{u_1}(\psi \le 0.95) \in [0.1753, 0.5922]$; tight controls `0.0` identically. |
| **`M114.T1.5`** | `proved (written proof, independently reviewed)` | `true` | **Discrete `(domain, subject, coordinate)` Difference Tracker & Exact `DTC` Identity:** $\mathrm{SliceLoss} = \Delta_{\mathrm{dec}} + \frac{1}{n}\mathrm{DTC}(X \mid Y)$ (`DTC >= 0`); explains why `99.0%`–`99.5%` defect-box touching mass and `SliceLoss = 0.3054` (`I_367`) / `0.2846` (`d6_1109`) upper-bound rather than lower-bound $\Delta_{\mathrm{dec}}$ (full cancellation on `C5_2`, `C5_4_KF`). |
| **`M114.T1.6`** | `proved (written proof, independently reviewed)` | `true` | **Rational Fraction-Graph Continuity $E_{p_n/q_n} \to E_{7/3}$ & Exact $E_{7k/(3k)}$ Invariance:** Proves $\vartheta(E_{7k/(3k)}) = k\vartheta_7$ $\forall k \ge 1$ and $\vartheta_{\mathrm{cont}}(\mathbb{R}/(7/3)\mathbb{Z}) = \vartheta_7/3$; explains $(7k-2)/(3k-1) \downarrow 7/3$ upper convergence (monotonic for $k \ge 2$ after $5/2 \to 12/5$) vs. $(7k+2)/(3k+1) \uparrow 7/3$ intermediate overshoot (`1.106720` at $142/61$) and decay toward $\vartheta_7/3$. |

---

## 1. Part 1 — Discrete Wake-Fiber Anti-Concentration & Barriers (`M114.T1.1`–`M114.T1.4`)

### 1.1 Exact Spectral Parseval & Gap-to-$H_2^{\mathrm{fiber}}$ Equivalence (`M114.T1.1`)
Let $u_1 = \frac{1}{2\cos(\pi/7)} \approx 0.55495813$, $p_0 = \frac{1}{1+2u_1} = \frac{\vartheta_7}{7} \approx 0.47395233$, and $K_{u_1} = p_0(I + u_1 A_{C_7}) \succeq 0$ with Fourier eigenvalues $\lambda_0 = 1$, $\lambda_{\pm 1} \approx 0.80193774$, $\lambda_{\pm 2} \approx 0.35689587$, $\lambda_{\pm 3} = 0$. For any independent set $I_n \subseteq C_7^{\boxtimes n}$ with $\mu = |I_n|^{-1}\mathbf{1}_{I_n}$, $\hat{\mu}(k) := \frac{1}{|I_n|}\sum_{x \in I_n} \omega^{k\cdot x}$, and $\psi_{u_1}(y) := ((I+u_1 A_{C_7})^{\otimes n}\mathbf{1}_{I_n})(y)$, define
$$\pi_{\mathrm{IS}}(k) := \frac{|I_n|}{7^n}|\hat{\mu}(k)|^2 \prod_{j=1}^n \big(1 + 2u_1\cos(2\pi k_j/7)\big) = \frac{|I_n|}{\vartheta_7^n}|\hat{\mu}(k)|^2 \prod_{j=1}^n \lambda_{k_j}.$$
1. **Probability & Rényi-2 Fiber Identity:** Since $\lambda_{k_j} \ge 0$ ($\lambda_{\pm 3} = 0$) and $(I + u_1 A_{C_7})^{\otimes n}|_{I_n\times I_n} = I_{|I_n|}$ by independence of $I_n$, $\sum_{k \in \mathbb{Z}_7^n} \pi_{\mathrm{IS}}(k) = \frac{1}{|I_n|}\langle \mathbf{1}_{I_n}, (I+u_1 A_{C_7})^{\otimes n}\mathbf{1}_{I_n}\rangle = 1$, with $\operatorname{supp}(\pi_{\mathrm{IS}}) \subseteq \{0,\pm 1,\pm 2\}^n$ and $\pi_{\mathrm{IS}}(0) = |I_n|/\vartheta_7^n = e^{-n g_n}$. By Parseval,
   $$\mathbb{E}_{q_{u_1}}[\psi_{u_1}(Y)] = \frac{p_0^n}{|I_n|}\sum_{y \in \mathbb{Z}_7^n} \psi_{u_1}(y)^2 = \sum_{k \in \{0,\pm 1,\pm 2\}^n} \pi_{\mathrm{IS}}(k)\,\lambda_1^{w_1(k)}\lambda_2^{w_2(k)} \in [\pi_{\mathrm{IS}}(0), 1],$$
   where $w_r(k) := \#\{j : k_j \equiv \pm r \pmod 7\}$. Applying Jensen to $-\ln$ immediately gives $H_2^{\mathrm{fiber}}(I_n) := -\frac{1}{n}\ln \mathbb{E}_{q_{u_1}}[\psi_{u_1}(Y)] \le \Delta_{\mathrm{dec}}(I_n) \le g_n$ and $H_2^{\mathrm{fiber}}(I_n) \le g_n$.
2. **Gap-to-$H_2$ Converse & Anti-Concentration:** Because $|\hat{\mu}(k)| \le 1$ and $\lambda_{k_j} \le 1$, every $k$ satisfies $\pi_{\mathrm{IS}}(k) \le \pi_{\mathrm{IS}}(0) = e^{-n g_n}$. On the Hamming ball $B(\delta n) := \{k \in \{0,\pm 1,\pm 2\}^n : w_1(k) + w_2(k) \le \delta n\}$, $|B(\delta n)| \le e^{n(h_2(\delta) + \delta\ln 4)}$. For any $g_n > 0$, choosing $\delta = \delta(g_n) > 0$ so $h_2(\delta) + \delta\ln 4 \le g_n/2$ gives $\pi_{\mathrm{IS}}(B(\delta n)) \le e^{-n g_n/2}$, and since $\lambda_2 < \lambda_1 < 1$,
   $$\mathbb{E}_{q_{u_1}}[\psi_{u_1}(Y)] \le \pi_{\mathrm{IS}}(B(\delta n)) + \big(1 - \pi_{\mathrm{IS}}(B(\delta n))\big)\lambda_1^{\delta n} < 1,$$
   forcing $H_2^{\mathrm{fiber}}(I_n) > 0$ for all finite $n$ with $g_n > 0$ and $H_2^{\mathrm{fiber}}(I_n) \ge c(g) > 0$ uniformly for $g_n \ge g > 0$, $n \ge n_0(g)$. Moreover, Markov's inequality on $\psi_{u_1} \ge 0$ converts any uniform $H_2^{\mathrm{fiber}} \ge c > 0$ into exponential anti-concentration $\mathbb{P}_{q_{u_1}}(\psi_{u_1}(Y) \le 1 - \eta) \ge 1 - \frac{e^{-cn}}{1-\eta} \to 1$. Hence $\liminf g_n > 0 \iff \liminf \Delta_{\mathrm{dec}}(I_n) > 0 \iff \liminf H_2^{\mathrm{fiber}}(I_n) > 0$.

### 1.2 Galois Exact Non-Saturation (`M114.T1.2`) & Barrier Refutations (`M114.T1.3`)
- **Galois Exact Non-Saturation (`M114.T1.2`):** The minimal polynomial of $u_1 = (2\cos(\pi/7))^{-1}$ is $u^3 - 2u^2 - u + 1 = 0$, whose Galois conjugate $\sigma(u_1) = (2\cos(3\pi/7))^{-1} \approx 2.24697960 > 1$. For any $\{0,1\}$ independent set $I_n \subseteq C_7^{\boxtimes n}$ and any $y \notin I_n$, $\psi_{u_1}(y) = \sum_{d=1}^n c_d(y)\,u_1^d \in \mathbb{Z}_{\ge 0}[u_1]$ has zero constant term. If $\psi_{u_1}(y) = 1$, at least one $c_d(y) \ge 1$ ($d \ge 1$), and applying $\sigma$ yields $1 = \sum_{d=1}^n c_d(y)\sigma(u_1)^d \ge \sigma(u_1) > 1$, contradiction. For $y \in I_n$, independence gives $\psi_{u_1}(y) = 1$. Thus $\{y : \psi_{u_1}(y) = 1\} = I_n$ and $q_{u_1}(\psi_{u_1} = 1) = p_0^n = (\vartheta_7/7)^n \approx 0.473952^n \to 0$ exponentially (verified exact on all `I_3..d6_1109` and Move 113 witnesses). On $C_5$, the conjugate is negative and $u_1^2 + u_1 = 1$, allowing $\psi_{u_1} \equiv 1$ identically (`C5_2`, `C5_4_KF`).
- **Why Fixed-Threshold Anti-Concentration, Hypercontractivity, & Galois Norm Alone Fail (`M114.T1.3`, `refuted`):**
  1. *Fixed threshold fails (`f_sharp`):* Because $\Delta_{\mathrm{dec}}$ has a $1/n$ normalization, $q_{u_1}(\psi_{u_1} \le 1-\eta) \ge \rho$ only forces $\Delta_{\mathrm{dec}} \ge \frac{\rho\ln(1/(1-\eta))}{n} = O(1/n) \to 0$. Soft distribution `f_sharp` ($n=2..5$) achieves `rate = 3.0819 -> 3.2213`, $q_{u_1}(\psi \le 0.95) = 0.97635 \to 0.999931$, and $\psi \le 1$ everywhere, yet $V_{\mathrm{wake}} = 0.000367 \to 1.82\times 10^{-6}$ and $n\Delta_{\mathrm{dec}} \to 0.147405$ ($\Delta_{\mathrm{dec}} = 0.029481 = O(1/n) \to 0$, $H_2^{\mathrm{fiber}} = 0.029479 \to 0$).
  2. *Hypercontractivity ($p>1$) fails (`g_unip4`):* On $\mathbb{Z}_7$, $\|K_{u_1} f\|_2 = \|f\|_p$ hits $p_{\mathrm{crit}} = 1.315124, 1.197850, 1.036934 > 1$ on $e_0, I_2, I_3$; any $L^p \to L^2$ ($p>1$) bound loses to $p_0^{-n}$ at density $p_0^n$ and holds equally for non-Boolean $g_{\mathrm{unip4}}$ ($\max|\psi-1| = 0.0$, $\Delta_{\mathrm{dec}} = 0$).
  3. *Galois norm is exponentially weak:* $|N_{\mathbb{Q}(u_1)/\mathbb{Q}}(\psi_{u_1}(y)-1)| \ge 1$ only yields $|\psi_{u_1}(y)-1| \ge (1 + 2\sigma(u_1))^{-2n} \approx 5.494^{-2n}$.
  4. *Product family `I_3^a x I_10^b`:* Keeps $\Delta_{\mathrm{dec}} \ge 0.035906$ and $H_2^{\mathrm{fiber}} \ge 0.026515$ (`0.046165..0.056425` and `0.031107..0.035699` across `I_3^1 x I_10^1..I_3^4 x I_10^2`) while $\max\psi_{u_1}$ grows exponentially (`1.2996..2.0807`).

### 1.3 Wake-Fiber Anti-Concentration Census (`M114.T1.4`)

| Benchmark | $d, M$ | Gap $g_n$ | $V_{\mathrm{wake}}$ | $\Delta_{\mathrm{dec}}$ | $H_2^{\mathrm{fiber}}$ | $\max\psi$ | $q(\psi \le .95)$ | $q(\psi=1) = p_0^d$ | $\pi_{\mathrm{IS}}(0)$ | $L^2(\{0,\pm 3\})$ |
|---|---|---|---|---|---|---|---|---|---|---|
| **`I_3`** | `1, 3` | `0.100650` | `0.033965` | `0.066684` | `0.040291` | `1.1099` | `0.1753` | `0.473952` | `0.904250` | `0.9094` |
| **`I_10`** | `2, 10` | `0.047969` | `0.012064` | `0.035906` | `0.026515` | `1.1709` | `0.4929` | `0.224631` | `0.908520` | `0.2547` |
| **`I_33`** | `3, 33` | `0.033759` | `0.004539` | `0.029221` | `0.025137` | `1.2658` | `0.5285` | `0.106464` | `0.903682` | `0.1606` |
| **`I_108`** | `4, 108` | `0.028729` | `0.003239` | `0.025490` | `0.022486` | `1.2574` | `0.5239` | `0.050459` | `0.891441` | `0.0541` |
| **`I_367`** | `5, 367` | `0.018190` | `0.001288` | `0.016901` | `0.015789` | `1.3815` | `0.5922` | `0.023915` | `0.913066` | `0.0331` |
| **`d6_1109`** | `6, 1109` | `0.030726` | `0.004711` | `0.026016` | `0.022085` | `1.5041` | `0.5915` | `0.011335` | `0.831639` | `0.0279` |
| **`PTS30_VFREE_H1`** | `3, 30` | `0.065529` | `0.009983` | `0.055546` | `0.047126` | `1.2658` | `0.6411` | `0.106464` | `0.821529` | `0.1556` |
| **`PTS32_GLOBAL_LIFT`** | `3, 32` | `0.044017` | `0.008648` | `0.035369` | `0.028092` | `1.3335` | `0.5633` | `0.106464` | `0.876297` | `0.2209` |
| **`PTS12_AX0_VORTEX`** | `3, 12` | `0.370960` | `0.260205` | `0.110755` | `0.082167` | `1.2319` | `0.6122` | `0.106464` | `0.328612` | `0.3502` |
| **`I10_sq`** | `4, 100` | `0.047969` | `0.012064` | `0.035906` | `0.026515` | `1.3710` | `0.5121` | `0.050459` | `0.825408` | `0.0649` |
| **`T_MDS`** | `3, 9` | `0.466854` | `0.198088` | `0.268766` | `0.234970` | `1.0000` | `0.8935` | `0.106464` | `0.246459` | `0.2531` |
| **`C5_2`, `C5_4_KF`** | `2/4, 5/25` | `0.0` | `0.0` | `0.0` | `0.0` | `1.0000` | `0.0` | — | — | — |
| **`C9_3_I64`** | `3, 64` | `0.086198` | `0.028929` | `0.057269` | `0.036138` | `1.2052` | `0.3390` | — | — | — |

---

## 2. Part 2 — Discrete $u_1$-Wake `(domain, subject, coordinate)` Difference Tracker (`M114.T1.5`)

Decomposing $\Delta_{\mathrm{dec}}(I_n)$ across posterior fiber support `domain` ($S(y) = \{x \in I_n : y \in N[x]\}$), box occupancy `subject` ($U_3(j)$ vs. $N_1(j) \cup N_2(j)$ from `M113.T1.4`), and `coordinate` $j$ ($H(X_j \mid Y, X_{<j})$ vs. $H(X_j \mid Y, X_{-j})$):
- **Exact Dual Total Correlation (`DTC`) Identity (`M114.T1.5`):** Since $H(X_j \mid Y, X_{<j}) - H(X_j \mid Y, X_{-j}) = I(X_j ; X_{>j} \mid Y, X_{<j}) \ge 0$, averaging over $j = 1, \dots, n$ gives:
  $$\mathrm{SliceLoss}(I_n) := c_G - \frac{1}{n}\sum_{j=1}^n H(X_j \mid Y, X_{-j}) = \Delta_{\mathrm{dec}}(I_n) + \frac{1}{n}\mathrm{DTC}(X \mid Y), \qquad \mathrm{DTC}(X \mid Y) := \sum_{j=1}^n I(X_j ; X_{>j} \mid Y, X_{<j}) \ge 0.$$
  Thus `SliceLoss` is an **upper bound** on $\Delta_{\mathrm{dec}}(I_n)$ (never a lower bound without controlling `DTC`). On `C5_2` and `C5_4_KF`, `SliceLoss = c_5 = 0.266007` is **100% cancelled** by `DTC/n = 0.266007`, leaving $\Delta_{\mathrm{dec}} = 0.0$.

| Benchmark | $\Delta_{\mathrm{dec}}$ | `SliceLoss` | `DTC/n` | `all_U3_some_ax` mass | `any_defect` mass | Polchinski axis losses $c_G - H(X_j \mid Y, X_{<j})$ |
|---|---|---|---|---|---|---|
| **`I_3`** | `0.066684` | `0.066684` | `0.000000` | `1.000000` | `0.000000` | `[0.066684]` |
| **`I_10`** | `0.035906` | `0.218613` | `0.182707` | `0.947395` | `0.452605` | `[-0.165033, 0.236844]` |
| **`I_33`** | `0.029221` | `0.254523` | `0.225302` | `0.561195` | `0.965511` | `[-0.272977, 0.128215, 0.232424]` |
| **`I_108`** | `0.025490` | `0.292045` | `0.266555` | `0.131008` | `1.000000` | `[-0.422784, -0.057664, 0.282767, 0.299641]` |
| **`I_367`** | `0.016901` | `0.305398` | `0.288497` | **`0.010300`** | `1.000000` | `[-0.467764, -0.167899, 0.125404, 0.289964, 0.304802]` |
| **`d6_1109`** | `0.026016` | `0.284617` | `0.258602` | **`0.005318`** | `1.000000` | `[-0.494860, -0.193333, 0.098229, 0.263149, 0.304325, 0.178582]` |
| **`PTS30_VFREE_H1`** | `0.055546` | `0.244947` | `0.189401` | `0.175056` | `1.000000` | `[-0.314413, 0.207345, 0.273307]` |
| **`PTS32_GLOBAL_LIFT`** | `0.035369` | `0.214814` | `0.179446` | `0.632219` | `0.888580` | `[-0.293275, 0.180768, 0.218613]` |
| **`T_MDS`** | `0.268766` | `0.309770` | `0.041004` | `0.000000` (`100%` pure def.) | `1.000000` | `[0.187011, 0.309518, 0.309770]` |
| **`C5_2`, `C5_4_KF`** | `0.000000` | `0.266007` | `0.266007` | `0.000000` | `0/1.0` | `C5_2: [-0.266007, 0.266007]` |

On `I_367` (`d=5`) and `d6_1109` (`d=6`), **98.97%** and **99.47%** of $q_{u_1}$-mass touches an $N_1 \cup N_2$ defect box on every axis (`all_U3_some_axis_mass` $= 0.0103$ and $0.0053$), and fibers $|S(y)| \in \{1..5\}$ carry all positive $\Delta_{\mathrm{dec}}$ mass. Closing `M113.T2.7` via $N_1 \cup N_2$ therefore requires bounding $\frac{1}{n}\mathrm{DTC}(X \mid Y)$ strictly below `SliceLoss` (or directly bounding $H(X \mid Y)$ via Shearer/block inequalities).

---

## 3. Part 3 — Rational Fraction-Graph Continuity $E_{p_n/q_n} \to E_{7/3}$ (`M114.T1.6`)

Define $E_{p/q}$ on $\mathbb{Z}_p$ with edges $q \le |u - v|_p \le p - q$ ($2 < p/q < 3$): verified exact isomorphisms $E_{5/2} \cong C_5$, $E_{7/3} \cong C_7$, $E_{9/4} \cong C_9$, and $\alpha(E_{p/q}) = q$ ($\{0, 1, \dots, q-1\}$).
1. **Exact $E_{7k/(3k)}$ Invariance & Continuum Limit (`proved`):**
   - For every $k \ge 1$, the floor map $\phi(u) = \lfloor u/k\rfloor$ is a graph homomorphism $E_{7k/(3k)} \to E_{7/3}$ with independent fibers of size $k$ ($E_{7k/(3k)} \subseteq E_{7/3}[\overline{K_k}]$), giving $\vartheta(E_{7k/(3k)}) \ge k\vartheta_7$ and $\Theta(E_{7k/(3k)}) \ge k\Theta(C_7)$; conversely, $k$ stride-$k$ disjoint copies $k\cdot C_7 \subseteq E_{7k/(3k)}$ give $\vartheta(E_{7k/(3k)}) \le k\vartheta_7$. Hence $\vartheta(E_{7k/(3k)}) = k\vartheta_7$ identically (verified for $k=1..40$).
   - On the continuum torus $T_{7/3} = \mathbb{R}/(7/3)\mathbb{Z}$ with closed edge condition $|x - y|_{7/3} \ge 1$, the positive-definite measure $\mu = \delta_0 + u_1(\delta_1 + \delta_{-1})$ ($\hat{\mu}(m) = 1 + 2u_1\cos(6\pi m/7) \ge 0$ for all $m \in \mathbb{Z}$) together with pullback from $E_{7/3}$ via $x \mapsto \lfloor 3x\rfloor$ proves $\vartheta_{\mathrm{cont}}(T_{7/3}) = \vartheta_7/3$ exactly.
2. **Two-Sided Convergence & Intermediate Lower-Sequence Overshoot:**
   - Upper sequence $(7k-2)/(3k-1) \downarrow 7/3$: $\vartheta/q$ descends monotonically for $k \ge 2$ (`1.119615` at $12/5 \to$ `1.116014` at $19/8 \to$ `1.109508` at $68/29 \to$ `1.106919` at $278/119 \to$ `1.106169` at $1118/479$, diff `+0.000280` above $\vartheta_7/3 = 1.10588907$, after `1.118034` at $5/2$).
   - Lower sequence $(7k+2)/(3k+1) \uparrow 7/3$: starts below $\vartheta_7/3$ (`1.090022` at $9/4$, `1.099360` at $16/7$, `1.104929` at $37/16$), crosses **above** $\vartheta_7/3$ by $k=10$ (`1.106347` at $72/31$, peaking `1.106720` at $142/61$), and decays back toward $\vartheta_7/3$ (`1.106342` at $1122/481$). *Mechanism:* when $\gcd(p_k, q_k) = 1$, frequencies $q_k m/p_k \bmod 1$ hit $1/2$ within $1/(2p_k)$, destroying $\delta_0 + u_1(\delta_{q_k}+\delta_{-q_k})$ and forcing dual mass to smear across $[q_k, \lfloor p_k/2\rfloor]$ with a smoothing penalty exceeding the $O(1/k)$ circumference deficit.
   - All LP values agree with `CLARABEL` SDP to `< 7.1e-8` across $p \le 40$.
   - Exact 2-power MILP capacities: $\alpha_2(E_{5/2}) = 5$ (`rate/q = 1.118034`, `gap = 0`), $\alpha_2(E_{7/3}) = 10$ (`1.054093`, `Vw = 0.012064, Dd = 0.035906`), $\alpha_2(E_{9/4}) = 18$ (`1.060660`, `Vw = 0.004188, Dd = 0.023119`), $\alpha_2(E_{12/5}) = 29$ (`1.077033`, `Vw = 0.006801, Dd = 0.031974`). Continuity of $\vartheta(E_{p_n/q_n})/q_n \to \vartheta_7/3$ confirms regularity of the Lovász relaxation at $7/3$ without separating $\Theta(C_7)$ from $\vartheta_7$.

---

## 4. Full A3 Calibration Gauntlet (`PASS` — `check_track1_wake_anticonc.py`)

| Control | Reference | Track 1 Verified Result | Status |
|---|---|---|---|
| `selftest`, `K_1..K_6_bar` | `calibration_suite.py` | `selftest = PASS`; `K_m_bar = 1.0..6.0` | **PASS** |
| `P_6`, `H_8`, `W32.3`, `G_27` | `vt_P6=3, H8<=3.301694`, `rk=7, vt=9` | `P_6=3.00000001`, `H_8=3.30169438`, `W32.3` (`3.28->2.134146`), `G_27 rk=7, vt=9.00000009` | **PASS** |
| `C_5^2`, `C_5^4_KF`, `C5_tree5/7/9`, `d=20` | `M=5, 25, 50, 250, 1250`, `mu>1` | `C5_2, C5_4_KF`: `gap=V_wake=Delta_dec=H2=0.0`; trees `0.014885->0.010632->0.008270`; `d20 = 32505856/9765625` | **PASS (exact)** |
| Paley `P_13^2`, `P_17^2` | $\alpha=3$, $\vartheta=\sqrt{p}$ | `alpha(P_13)=alpha(P_17)=3`; `vt=3.605551, 4.123106`; `max|psi-1|=0.0` | **PASS (exact)** |
| `C_9^{\boxtimes 3}` (`729v`) | Sparse `I_64` + 4-pt $\psi=1$ | `I_64`: `Vw=0.028929, Dd=0.057269, H2=0.036138`; 4-pt `|psi(0)-1| = 1e-15` | **PASS (exact)** |

---

## 5. Reproduction

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  python3 -B -W error research/08_open_exploration/2027-01-01_move114-wake-anticonc-krein4-nonperfect-renewal/checks/check_track1_wake_anticonc.py
```

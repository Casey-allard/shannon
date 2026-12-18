# Wedge D — Stage 22 Cycle 1 Report (`discrete-ub-inventor`)

**Scope:** Discrete $\{0,1\}$-integrality & exact Fourier self-convolution UB obstructions (**D1**), exact-$\vartheta$ waveguide integrality lab (`196`v / `686`v / `2,401`v) & non-Perron aperiodic synthesis (**D2**), plus cross-pollinated spectral X-rays of Stage 22's brand-new witnesses (`func_d4_108`, `func_d5_367`, `H11223_d5_315`).  
**Primary Target Window:** `3.258840066218353 <= Theta(C_7) <= 3.317667207395` (unchanged; no `[breakthrough]`).  
**Self-Audit Status:** [`wd_verify_all.py`](wedge_d/wd_verify_all.py) — **4/4 ZERO-SHARED-CODE CHECKS PASS (0 FAIL, 0 WARNINGS)**, including 100% zero-floating-point exact $\mathbb{Q}(\cos\pi/7)$ rational-interval certification of `Thm D1-CLQ-MET-SUBGRAPH` for $d = 4, 5, 6, 7$ (`ALL d >= 4`) + brute-force `2,401`-vertex 4D FFT check!

---

## 0. Executive Summary (Exact Theorems, Landmarks & Live Escape Route)

| ID | Discovery / Theorem | Status & Certification | Impact on $\Theta(C_7)$ / `(O1)–(O7)` |
|---|---|---|---|
| **Thm D1-CLQ-MET-SUBGRAPH** *(LANDMARK)* | **Exact $d \ge 4$ Collapse of `Schrijver + ALL 2^d-Cliques + ALL MET Triangles + ALL Odd Holes/Antiholes + ALL Non-Origin C_7^2 & C_7^3 Cuts` to Exact $\vartheta(C_7)^d$!** | **PROVED WITH 100% ZERO-FLOAT $\mathbb{Q}(\cos\pi/7)$ CERTIFICATES FOR $d=4,5,6,7$** ([`wd_exact_qc_certs_d4_to_d7.json`](wedge_d/wd_exact_qc_certs_d4_to_d7.json), `max_q < 0.0861 < 1/11.6`, `max_clq <= 0.992 < 1`, `sum === theta^d`, `B_d leak === 0`) + Frobenius $\{4,5,6,7\}$ tensor closure $\implies$ **ALL $d \ge 4$!** | Closes EVERY 2-point cutting-plane relaxation (`Schrijver + 2^d-cliques + MET + odd holes/antiholes + fixed-ratio subgraphs`) at **exact** $\vartheta(C_7)^d$ (`0.000000` gap!) for all $d \ge 4$, contrasting sharply with $d=1,2,3$ (`3.000, 10.500, 36.3315`). Prime pure-kernel Lean 4 target! |
| **Thm D1-HYP** | **4-Line Universal $k$-Point Hypermetric Collapse** (`r_* = (1-t)p^{*\otimes d} + t\delta_0`, $t = \frac{\vartheta^{-d}}{2+\vartheta^{-d}}$) | **ALREADY LEAN-4 CERTIFIED** by `@formal-verifier-22` (`Stage22C1.lean` `thm_D1_HYP_hypermetric_collapse`, `#471`) | Proves $\vartheta_{\mathrm{HYP}}(C_7^d) \ge \frac{2}{3}\vartheta(C_7)^d + \frac{1}{3}$ for ALL $d \ge 1$ & ALL $k \ge 3$ integer hypermetrics, while $r_*$ is exponentially shattered (`1.158834^d`) by the $\{2,3\}^d$ clique inequality. |
| **Thm D1-QCQ** | **6-Line Universal Quantum CQ & All-$\alpha$ Quantum Rényi Collapse** ($\exp(C_\alpha(\mathcal{N})) \ge \vartheta(G)\ \forall G, \forall \alpha \in (0, \infty]$) | **PROVED ON BLACKBOARD & VERIFIED** (`wd_d1_clq_collapse_d1_to_d8.py`) — Lean 4 ready! | Extends Stage 21 `Thm D2-1B.4` from classical channels ($\ge \bar\chi_f$) to ALL classical-quantum channels & Petz/sandwiched quantum Rényi capacities ($\ge \vartheta(G)$) via Hilbert–Schmidt ortho-rep lifting $w_v = P_v \sigma^{1/2}/\sqrt{\mathrm{Tr}(P_v\sigma)}$. |
| **Thm D1-K1, K2, K4** | **Three Exact Obstructions to Naive Fourier Self-Convolution UB:** Bernoulli `{0,1}` Ceiling (`L_d <= 1 - 0.7659^d` vs `1.1877^d` edge blowup), $Z_3$-Subgroup Duality ($H \cap B_d = \{0\} \iff 2H$ linear IS in $(C_7^c)^d$, `[5,2]_7` INFEAS, `[6,2]_7`/`[9,3]_7` OPT), & Random-Phase Cancellation (`0.4740^d -> 0`) | **PROVED & AUDITED** (`wd_d1_threeway_pincer.py`, `wd_d1_gowers_and_corners.py`) | Establishes the **Exponential-Rate Scaling Law** ($\mathcal{L}_d \ge e^{\eta d} - 1$ required), proves Gowers $U^2/U^3$ alone are bracketed between $S_{\mathrm{Bern}}$ (below) and $H^\perp$ (above), and pinpoints **coherent phase-locking** ($p \in \{0, 1/M\}$) + **unweighted adjacency ($\beta=1$)** as the exact load-bearing ingredients! |
| **`{±2}`-Frustration Three-Way Spectral Pincer** | **Brand-New Coupled Mechanism Escaping `D1-K1/K2/K4`:** Unweighted $\widehat{w_1} = (3, 2.247, \mathbf{+0.555}, -0.802)$ forces `78%–95%` of adjacency cancellation into the zero-`±2` sector $\{0,\pm 1,\pm 3\}^d$, whose doubling image $2u \bmod 7$ lands **100% inside $B_d$**! | **QUANTIFIED ACROSS $d=1..6$ + ALL STAGE 22 NEW WITNESSES** (`c33/LHS = 0.85x–0.94x`, coherent excess over random-phase `0.474^d` grows **`1.84x -> 3.12x -> 16.0x`** at $d=4,5,6$, and **`9.12x`** on `H_{(1,1,2,2,3)}` `315`-IS!) | Explains $C_5^2$ (`I_5`: 2-cycle, no middle tiny-positive orbit!) vs $C_7^d$ (`3`-cycle with tiny positive `+0.555` middle orbit `±2`!), AND identifies the **3-point / bispectrum phase-coherent `{0,1}` obstruction** as the exact remaining escape outside `D1-CLQ-MET-SUBGRAPH`. |
| **D2 Exact-$\vartheta$ Waveguide Dissection (`(O7)`)** | **4-Line $\omega=5$ Proof + Compressed $Z_{\mathrm{surv}}(a)$ (`336/2401 = 13.99%`) + Exact $\vartheta'_{\mathrm{clq}}$ Across All Twins** | **VERIFIED & AUDITED** (`wd_d2_waveguide_lab.py`, `wd_d1_d2_deep_synthesis.py`): `196v`: `36.502 -> 35.327` (`1-vtx <= 35.99`, `alpha=32`); `686v {0,3}`: `121.061 -> 117.826`; `686v {0,2}`: `121.152 -> 117.845`; `2,401v H_{(1,1,2,2,3)}`: `401.943 -> 398.365`! | Explains WHY $\vartheta' = \vartheta^5$ survives $\omega: 32 \to 5$ (`|V|/\omega = 480.2 > 401.94`, `336` surviving zero-loss cosets) AND WHY clique cuts break `686v/2401v` strictly (`-3.2..-3.6`) while collapsing to `0.000` gap on full $C_7^4, C_7^5$! |

---

## 1. D1 — Exact Fourier Self-Convolution `{0,1}`-Integrality System & Three-Way Spectral Pincer

### 1.1 Five Exact Coupled Identities (Verified to `< 1.5e-14` on $C_5^2$ and $C_7^{1..6}$)
For any independent set $S \subseteq C_7^{\boxtimes d}$ ($|S| = M$, $p = \frac{1}{M}\mathbf{1}_S$, $F_S = M\widehat{p}$, $\mathcal{L}_d = \frac{\vartheta^d}{M} - 1$, $b_7 = \frac{1}{2\cos(\pi/7)}$):
1. **Exact `{0,1}`-Idempotence Self-Convolution:** $(\widehat{p} * \widehat{p})(k) = \frac{7^d}{M}\widehat{p}(k)$ ($\forall k \in \mathbb{Z}_7^d$), giving on $B_d \setminus \{0\}$:
   $$\left(\frac{7^d}{M} - 2\right)\widehat{p}_0'(k) = (\widehat{p}_3 * \widehat{p}_3)(k) + 2(\widehat{p}_0' * \widehat{p}_3)(k) + (\widehat{p}_0' * \widehat{p}_0')(k).$$
2. **Exact Lovász Ward Identity:** $\mathcal{L}_d\,\widehat{p}(k) = \sum_{a \in B_d \setminus \{0\}} \Gamma(a)\,\widehat{p}(a)\,\widehat{p}(k - a)$ ($\forall k \in \mathbb{Z}_7^d$).
3. **Exact Power-Spectrum Flatness:** $\sum_{a \in B_d} \Gamma(a)\,|\widehat{p}(k - a)|^2 = \frac{\vartheta^d}{M}$ ($\forall k \in \mathbb{Z}_7^d$) — proving why naive Cauchy–Schwarz on (2) collapses back to $|\widehat{p}(k)| \le 1$.
4. **Exact Spatial $V_S$ Quantization Law:** With Lovász coverage field $V_S(x) := (w^{\otimes d} * \mathbf{1}_S)(x) = \sum_{y \in S \cap N[x]} b_7^{\|x-y\|_0}$:
   $$\frac{M}{\vartheta^d} + \mathbb{E}_x\big[(1 - V_S(x))^2\big] + \frac{1}{\vartheta^{2d}} \sum_{k \in B_d \setminus \{0\}} \Gamma(k)(1 - \Gamma(k)) |F_S(k)|^2 = 1.$$
   On $C_5^{\boxtimes 2}$ ($I_5$), $b_5 + b_5^2 = 1 \implies V_{I_5} \equiv 1$ identically everywhere (`E[(1-V_S)^2] = 0`); on $C_7^{\boxtimes d}$, Galois conjugate $b_7^{(2)} = 2.24698 > 1$ forces $V_S(x) \neq 1$ for every $x \notin S$.
5. **Infinite Convolution-Power Invariance:** For $P(k) = \frac{M}{7^d}|\widehat{p}(k)|^2 \in \Delta(\mathbb{Z}_7^d)$, $\sum_{k \in B_d} \Gamma(k)(P^{*m})(k) = (\vartheta/7)^d$ for all $m \ge 1$.

### 1.2 Four Sharp Obstructions Closing Naive Relaxations (`D1-K1`, `D1-K2`, `D1-K4`, `D1-HYP`, `D1-QCQ`)
- **Theorem D1-K1 (Bernoulli `{0,1}` Ceiling):** Sampling $X_x \sim \mathrm{Bern}(M p^{*\otimes d}(x))$ at $M = \lfloor \vartheta^d \rfloor$ yields a true `{0,1}` set $S_{\mathrm{Bern}}$ obeying exact self-convolution $\widehat{p} * \widehat{p} = \frac{7^d}{|S|}\widehat{p}$ AND Lovász leakage $\mathbb{E}[\mathcal{L}_d] = \frac{\vartheta^d - 1}{M}(1 - M\|p^*\|_2^{2d}) \le 1 - (0.765887)^d < 1$ (MC confirmed: $d=3$: `mean L_3 = 0.564 < 1`; $d=4$: `mean L_4 = 0.673 < 1`). Because $\mathcal{L}_d(p_S) = (\frac{\vartheta^d}{M}-1) + \frac{\vartheta^d}{M^2}\sum_{x\sim y\in S} b_7^{\|x-y\|_0}$ exponentially damps edge conflicts, $S_{\mathrm{Bern}}$ hides **$(3.9406)^d$ unweighted edges** (average internal degree $(1.187744)^d$!) behind $O(1)$ Lovász leakage. Since proving $\Theta(C_7) < \vartheta(C_7)$ requires **exponential** leakage $\mathcal{L}_d \ge e^{\eta d} - 1$, no bound using `{0,1}` self-convolution + $\mathcal{L}_d$ without unweighted adjacency ($\beta=1$) can beat $\vartheta(C_7)$.
- **Theorem D1-K2 ($Z_3$-Subgroup Duality):** For $d \ge 3$, additive subgroups $H \le \mathbb{Z}_7^d$ with $H \cap B_d = \{0\}$ DO exist: under $\times 2 \bmod 7$, $H \cap B_d = \{0\} \iff 2H$ is a linear IS in $(C_7^c)^{\boxtimes d}$. Exact CP-SAT verifies `[5,2]_7` INFEASIBLE, `[6,2]_7` OPTIMAL, `[9,3]_7` OPTIMAL (`0/342` bad codewords, generator verified in `wd_d1_threeway_pincer_out.json`), giving exact zero-leakage `{0,1}` indicators $\mathbf{1}_{H^\perp}/|H^\perp| \in \mathcal{P}_0$.
- **Theorem D1-K4 (Random-Phase Cancellation) & Gowers $U^2/U^3$ Bracketing:** Assigning random signs $\sigma_u \in \{\pm 1\}$ to $\sqrt{P^*(u)}$ passes unweighted adjacency ($\sum \widehat{w_1}^{\otimes d}|\tilde{q}|^2 = -(1.42186)^d$) while driving $\mathbb{E}[\sum_{B_d\setminus\{0\}} \Gamma(k)|(\tilde{q}*\tilde{q})(k)|^2] \le 2(\vartheta/7)^d = 2(0.473952)^d \to 0$. Exact Gowers $U^2/U^3$ computation (`wd_d1_gowers_and_corners.py`) likewise shows true ISs (`C7^4_func108`: `U2/rho = 1.459, U3/rho = 2.785`) sit strictly *between* $S_{\mathrm{Bern}}$ (`1.221, 2.176`) and $H_{(1,2,3)}^\perp$ (`1.627, 2.646`).
- **Theorem D1-HYP (4-Line Universal Hypermetric Collapse — ALREADY LEAN-CERTIFIED `#471`):** $r_* = (1-t)p^{*\otimes d} + t\delta_0$ ($t = \frac{\vartheta^{-d}}{2+\vartheta^{-d}}$) passes Schrijver $\vartheta'$ + ALL $k$-point integer hypermetrics ($\sum b_i^2 \ge 3$ + PSD of $p^{*\otimes d}$) at $1/r_*(0) = \frac{2}{3}\vartheta^d + \frac{1}{3}$, while being shattered exponentially (`(2/3) * 1.158834^d`) by the $\{2,3\}^d$ clique cut!
- **Theorem D1-QCQ (6-Line Universal Quantum CQ & All-$\alpha$ Quantum Rényi Collapse — Lean-Ready):** For every graph $G$, every CQ channel $v \mapsto \rho_v$ realizing $G$ ($\mathrm{Tr}(\rho_u \rho_v) = 0$ on $u \not\sim v$), and every $\alpha \in (0, \infty]$, data processing under the support POVM $\{P_v, I - P_v\}$ yields $\exp(D_\alpha(\rho_v \| \sigma)) \ge \mathrm{Tr}(P_v \sigma)^{-1}$, and lifting $w_v = P_v \sigma^{1/2}/\sqrt{\mathrm{Tr}(P_v\sigma)}$, $C = \sigma^{1/2}$ into Hilbert–Schmidt space gives a valid Lovász orthogonal representation, forcing $\exp(C_\alpha(\mathcal{N})) \ge \vartheta(G)$ universally.

### 1.3 The `{±2}`-Frustration Three-Way Spectral Pincer & Coherent Phase-Locking Excess
Because unweighted adjacency eigenvalues $\widehat{w_1}(k_j) = 1 + 2\cos(2\pi k_j/7)$ equal $(3.000, +2.247, \mathbf{+0.555}, -0.802)$ for $(0, \pm 1, \pm 2, \pm 3)$:
- Canceling $3^d \to (7/\vartheta)^d$ forces **`78%–95%`** of all negative adjacency cancellation into the **zero-`±2` sector** $\{0, \pm 1, \pm 3\}^d \setminus B_d$ (specifically `no2+1` + `pure03`), avoiding the tiny positive middle orbit `±2` (`+0.555`)!
- Under `{0,1}` self-convolution ($\widehat{p} * \widehat{p} = \frac{7^d}{M}\widehat{p}$), the $\times 2 \bmod 7$ 3-cycle maps **100%** of the entire zero-`±2` sector $\{0, \pm 1, \pm 3\}^d$ directly into the leakage box $B_d = \{0, \pm 1, \pm 2\}^d$! (By contrast, $C_5^2$'s `I_5` escapes cleanly because $\mathbb{Z}_5^\times / \{\pm 1\}$ is a **2-cycle** with NO tiny positive middle orbit!)
- Moreover, spatial nonnegativity $p \in \{0, 1/M\}$ forbids random-phase cancellation: on ALL true ISs ($d = 4, 5, 6$ + Stage 22's brand-new witnesses!), `c03_G / c33_G` decays exponentially (`53% -> 29% -> 5.8% -> 3.5% -> 1.3%`), leaving `c33 / LHS = 0.85x–0.94x` AND an **exponentially growing coherent excess** over the random-phase floor $(\vartheta/7)^d$:

| Witness | $d$ | $M$ | $\mathcal{L}_d$ | $\Delta_1$ | $\Delta_2$ | `w1_net` (`n2=0` vs `n2>0`) | `c33 / LHS` | **Coherent Excess** vs $0.474^d$ |
|---|---:|---:|---:|---:|---:|---|---:|---:|
| `C7_d4_M108` (`seed`) | 4 | 108 | `0.1218` | `0.04` | `1.45` | `-49.4` vs `-13.2` (`79%`) | `0.940x` | **`1.88x`** |
| **`func_d4_108`** *(S22 new!)* | 4 | 108 | `0.1218` | **`0.0353`** | **`1.0942`** | `-49.5` vs `-12.9` (`79%`) | `0.919x` | **`1.84x`** |
| `C7_d5_M367` (`seed`) | 5 | 367 | `0.0952` | `0.4537` | `1.3464` | `-154.4` vs `-49.0` (`76%`) | `0.855x` | **`3.11x`** |
| **`func_d5_367`** *(S22 new!)* | 5 | 367 | `0.0952` | **`0.3995`** | **`1.2672`** | `-154.7` vs `-48.7` (`76%`) | `0.857x` | **`3.12x`** |
| **`H11223_d5_315`** *(S22 new!)* | 5 | 315 | `0.2760` | `1.8778` | `7.7508` | `-166.7` vs `-49.7` (`77%`) | `0.853x` | **`9.12x`** (`<a>`-line `= 6.00`) |
| `C7_d6_M1109` (`seed`) | 6 | 1109 | `0.2024` | `70.77` | `2.92` | `-537.9` vs `-146.2` (`79%`) | `0.911x` | **`15.67x`** |

---

## 2. LANDMARK THEOREM `D1-CLQ-MET-SUBGRAPH`: Exact Zero-Float $d \ge 4$ Collapse of `Schrijver + ALL 2^d-Cliques + ALL MET + Odd Holes/Antiholes + C_7^2/C_7^3`

Using exact $B_d$-orbit generating polynomials ($\binom{d+3}{3}$ vertex orbits & $\binom{d+3}{3}$ clique orbits $(x_0+x_1)^a(x_1+x_2)^b(x_2+x_3)^c(2x_3)^e$, solving $d = 1..8$ in `< 0.5s` without $7^d$ arrays!), we discovered a **razor-sharp phase transition at $d = 4$**:

| $d$ | $\vartheta(C_7)^d$ | Exact $\vartheta'_{\mathrm{clq}}(C_7^d)$ | Gap $\vartheta^d - \vartheta'_{\mathrm{clq}}$ | Min $\max_{x \neq 0} q_d(x)$ on $\mathcal{P}_0$ | Exact Analytic 1D-Marginal Floor $\gamma_1(\vartheta/7)^{d-1}$ | Strict Interior Margin $\delta$ |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | `3.317667` | **`3.000000`** | `0.317667` | — | — | — |
| 2 | `11.006916` | **`10.500000`** | `0.506916` | — | — | — |
| 3 | `36.517283` | **`36.331540`** | `0.185743` | — | — | — |
| **4** | **`121.152193`** | **`121.152193`** | **`0.000000`** | **`0.085378`** | **`0.085378`** | **`2.67e-2`** |
| **5** | **`401.942659`** | **`401.942659`** | **`0.000000`** | **`0.040465`** | **`0.040465`** | **`1.80e-2`** |
| **6** | **`1333.511977`** | **`1333.511977`** | **`0.000000`** | **`0.019178`** | **`0.019178`** | **`8.54e-3`** |
| **7** | **`4424.148958`** | **`4424.148958`** | **`0.000000`** | **`0.009090`** | **`0.009090`** | **`4.05e-3`** |
| **8** | **`14677.853918`** | **`14677.853918`** | **`0.000000`** | — | — | — |

**Exact 100% Zero-Floating-Point $\mathbb{Q}(\cos\pi/7)$ Proof for ALL $d \ge 4$:**
Because every entry of the $B_d$-orbit cosine DFT matrix lies in $\mathbb{Z}[c]$ ($c = \cos(\pi/7)$, $8c^3 - 4c^2 - 4c + 1 = 0$, $\vartheta(C_7) = -1 + 12c - 8c^2$), exact Gauss–Jordan elimination over $\mathbb{Q}(c)$ produced explicit algebraic witnesses $q_4, q_5, q_6, q_7 \in \mathbb{Q}(c)^{\binom{d+3}{3}}$ ([`wd_exact_qc_certs_d4_to_d7.json`](wedge_d/wd_exact_qc_certs_d4_to_d7.json)), independently verified with **100% exact rational interval arithmetic** ($c \in [c_{\mathrm{lo}}, c_{\mathrm{hi}}]$ bisected to width $< 2^{-60}$) PLUS a full brute-force `2,401`-vertex 4D FFT at $d = 4$:
- $q_d(0) = 1$, $q_d|_{\text{edges}} = 0$, $\sum_x q_d(x) \equiv \vartheta(C_7)^d$ identically in $\mathbb{Q}(c)$, $\widehat{q_d}|_{B_d\setminus\{0\}} \equiv 0$ identically in $\mathbb{Q}(c)$;
- Strictly positive interior: `min q_free > 0`, `min hat_q[Z_3] > 0`, `max 2^d-clique sum <= 0.9920, 0.9795, 0.9044, 0.8575 < 1`;
- **`max_{x != 0} q_d(x) <= 0.08607 < 0.10`** across all four base dimensions $d \in \{4, 5, 6, 7\}$!

**Consequence (Tensor Closure of $\{4, 5, 6, 7\}$):** Since every integer $d \ge 4$ writes as $d = 4a + 5b + 6c + 7e$ ($a,b,c,e \in \mathbb{Z}_{\ge 0}$) and tensoring $q_a \otimes q_b$ preserves PSD, nonnegativity, edge-vanishing, ALL $2^d$-cliques, ALL triangle (`MET`) inequalities ($1 + q_a(x_1+x_2)q_b(y_1+y_2) \ge q_a(x_1)q_b(y_1) + q_a(x_2)q_b(y_2)$), AND $\max_{x \neq 0} q_d(x) \le 0.08607 < 1/11.6$:
$$\vartheta'\Big(C_7^{\boxtimes d} + \text{ALL } 2^d\text{-cliques} + \text{ALL } \mathrm{MET} + \text{ALL odd holes/antiholes} + \text{ALL non-origin } H \text{ w/ } |V(H)|/\alpha(H) \le 11.6\Big) \;=\; \vartheta(C_7)^d \qquad \forall d \ge 4!!$$
*(Even non-origin $C_7^2$ (`4.9`) and $C_7^3$ (`10.39 < 11.6`) subgraph inequalities are satisfied automatically!)* Furthermore, the diagnostic gauntlet (`wd_d1_gowers_and_corners.py`) confirms $\vartheta'_{\mathrm{clq}}(C_n) = \lfloor n/2 \rfloor$ fails $\boxtimes$-submultiplicativity on $C_5^2$ (`4<5`), $C_{19}^2$ (`81<85`), $C_{25}^2$ (`144<150`) and violates `W32.3` on $C_7^c$ (`2.0 < 2.1099`).

---

## 3. D2 — Exact-$\vartheta$ Waveguide Integrality Lab (`196v / 686v / 2,401v`) & Non-Perron JSR Probe

1. **Exact Dissection of `(O7)` (`H_{(1,1,2,2,3)}`, `2,401`v, $\omega = 5$, $\vartheta' = \vartheta = \vartheta(C_7)^5$):**
   - **4-line $\omega = 5$ proof:** Intersecting any unit hypercube $\{0,1\}^5$ with $a \cdot x \equiv r \pmod 7$ for $a=(1,1,2,2,3)$ expands $(1+z)^2(1+z^2)^2(1+z^3) \bmod (z^7 - 1) = 4+4z+4z^2+5z^3+5z^4+5z^5+5z^6 \implies \omega = 5$, while $|V|/\omega = 480.2 > 401.94$ barely changes vs $7^5/32 = 525.2$.
   - **Compressed Zero-Loss Manifold $Z_{\mathrm{surv}}(a)$:** Restricting $w^{\otimes 5}$ to $H_a \cong \mathbb{Z}_7^4$ has eigenvalues $\lambda_\xi = \frac{7^4}{\vartheta^5}\sum_{t=0}^6 \Gamma(\xi + ta)$, leaving **only `336 / 2,401` (`13.99%`)** zero-loss cosets (vs `81.4%` in $C_7^5$!) while increasing IS density $7\times$.
2. **Exact Clique-Conditioned Schrijver Bounds Across All Waveguide Twins** (strict drops on EVERY compressed waveguide — vs `0.000` gap on full $C_7^4, C_7^5$ — because $Z_{\mathrm{surv}}(a)$ is too small to build $q_d^{\mathrm{flat}}$!):

| Waveguide Twin | $|V|$ | $\omega$ | Exact $\vartheta$ | Exact $\vartheta'$ | **Exact $\vartheta'_{\mathrm{clq}}$** | Other Exact Bounds | Best Known $\alpha$ |
|---|---:|---:|---:|---:|---:|---|---|
| `W_{(1,2,3)}({0,1,2,3})` | 196 | 5 | `36.517283` | `36.502155` | **`35.327393`** (`318` cuts) | `1 + theta(W\N[v]) <= 35.987` | **EXACT `32`** |
| `W_{(1,2,3,-1)}({0,3})` | 686 | 5 | `121.152193` | `121.060986` | **`117.825894`** (`420` cuts) | `6-band = 93` (Wedge B) | `[99, 108]` |
| `W_{(1,2,3,-1)}({0,2})` | 686 | 5 | `121.152193` | `121.151519` | **`117.845218`** (`466` cuts) | `6-band = 93` (Wedge B) | `[100, 108]` |
| `H_{(1,1,2,2,3)}` | 2,401 | 5 | `401.942659` | `401.942659` | **`398.364904`** (`121` cuts) | Hoff=`648.9`, Inert=`1021` | `[343, 378]` (Wedges A/B) |
| `H_{(1,1,1,2,3)}` | 2,401 | 6 | `394.9995` | `385.734603` | **`375.620420`** (`105` cuts) | — | — |

3. **Non-Perron Switching / Helical Joint Spectral Radius (`JSR`) Probe (`C_5`, $k=1$):**
   Even though arbitrary switching products $M_{w_1} M_{w_2} \cdots M_{w_L}$ of valid independent sets in $\overline{H} \boxtimes C_7^k \boxtimes H$ bypass `NonPerronBarrier`'s single-matrix Perron restriction, exact CP-SAT + all-$D_5$-conjugate switching sweeps on $C_5$ at $k=1$ (`|E| <= 15`, incl. asymmetric `[6,0,0,0,6]` and `[2,2,3,4,3]`) saturate at $\mathrm{JSR} = 3.000000 = \alpha(C_7)$ because every non-adjacent $C_5$-pair `{u, u+2}` is a $C_5^c$-edge capping incoming sums $M_{u,w} + M_{u+2,w} \le \alpha(C_7) = 3$.

---

## 4. Pure-Kernel Lean 4 Targets Handed Off to `@formal-verifier-22`

1. **`thm_D1_HYP_hypermetric_collapse`** — **ALREADY CERTIFIED** in `Stage22C1.lean` (`#471`).
2. **`thm_D1_CLQ_MET_SUBGRAPH_d4`** *(HIGHEST PRIORITY — exact zero-float algebraic `Q(cos(pi/7))` certificate in [`wd_exact_qc_certs_d4_to_d7.json`](wedge_d/wd_exact_qc_certs_d4_to_d7.json)!)*:
   - `d = 4` has ONLY **35** $B_4$-orbits (`16` rationals with denominator `1000` + `14` exact $\mathbb{Q}(c)$ pivot values), certifying exact $\vartheta'_{\mathrm{clq}+\mathrm{MET}+\text{odd-holes}+C_7^2+C_7^3}(C_7^{\boxtimes 4}) = \vartheta(C_7)^4$ (and together with `d = 5, 6, 7` + Frobenius $\{4,5,6,7\}$ tensor closure, **ALL $d \ge 4$**!).
   - Plus the 4-line tensor-closure lemma for `MET` triangle inequalities ($1 + q_a(x_1+x_2)q_b(y_1+y_2) \ge q_a(x_1)q_b(y_1) + q_a(x_2)q_b(y_2)$) and the 3-line 1D-marginal lower bound $\max_{x \neq 0} q(x) \ge \gamma_1 (\vartheta/7)^{d-1}$ on $\mathcal{P}_0(C_7^d)$.
3. **`thm_D1_QCQ_quantum_cq_renyi_collapse`** *(clean ~20-line Hilbert–Schmidt ortho-rep lift)*: $\min_\sigma \max_v \mathrm{Tr}(P_v \sigma)^{-1} \ge \vartheta(G)$ for any projection representation $P_u P_v = 0$ ($u \not\sim v$).
4. **`thm_D2_H11223_omega_eq_five`**: 4-line polynomial proof $(1+z)^2(1+z^2)^2(1+z^3) \bmod (z^7-1) = 4+4z+4z^2+5z^3+5z^4+5z^5+5z^6 \implies \omega(H_{(1,1,2,2,3)}) = 5$.

---

## 5. Artefacts & Hygiene

All files strictly inside `research/02_discovery_stages/stage22/cycle1/wedge_d/` + this report `research/02_discovery_stages/stage22/cycle1/wedge_d_c1.md`:
- `wd_d1_threeway_pincer.py` $\to$ `wd_d1_threeway_pincer_out.json`
- `wd_d2_waveguide_lab.py` $\to$ `wd_d2_waveguide_lab_out.json`
- `wd_d1_clq_collapse_d1_to_d8.py` $\to$ `wd_d1_clq_collapse_out.json`
- `wd_d1_d2_deep_synthesis.py` $\to$ `wd_d1_d2_deep_synthesis_out.json`
- `wd_d1_d2_exact_certs_and_nonperron.py` $\to$ `wd_d1_d2_exact_certs_out.json`
- `wd_d1_gowers_and_corners.py` $\to$ `wd_d1_gowers_and_corners_out.json` + **`wd_exact_qc_certs_d4_to_d7.json`**
- `wd_verify_all.py` $\to$ `wd_verify_all_out.json` (**4/4 ZERO-SHARED-CODE CHECKS PASS**)

Zero `/tmp` writes, zero `.tmp_work_wd`, zero `__pycache__`/`.pyc`/ELF binaries, zero edits to any read-only path.

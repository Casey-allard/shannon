# Track A Report: Asymptotic Genus-2 MacWilliams Scaling & Dual/Primal Theory

**Directory:** `/home/callard/shannon/research/04_specialized_attacks/linear_code_gateway_v2/genus2_asymptotic/`  
**Artifacts:**
- `genus2_exact_builder.cpp` (C++17 + OpenMP + AVX-512 Glynn $2^{d-1}$ permanent builder)
- `probeA1_genus2_scaling.py` $\to$ `probeA1_out.json`
- `probeA2_asymptotic_genus2_theory.py` $\to$ `probeA2_out.json`

---

## Executive Summary

1. **Exact Genus-2 Scaling to $d = 7$ with ZERO `status_4` Failures (Probe A1):**
   - Our AVX-512 Glynn permanent C++ builder computes the exact $3{,}001 \times 2{,}446$ Genus-2 Krawtchouk matrix $K_{\mathrm{adm}}^{(2)}$ on $\mathbb{F}_7^7$ in **12.04 s** (12 CPU threads, zero GPU).
   - **100% Mandatory Self-Test Gate Passed:** exact involution $\|K^2 - p^{2d} I\|_\infty / p^{2d} \le 7.496 \times 10^{-13}$ across $\mathbb{F}_5^{2..6}$ and $\mathbb{F}_7^{3..6}$; exact MacWilliams identity $\le 4.077 \times 10^{-11}$ across $\mathbb{F}_5^{5,6}$, $\mathbb{F}_7^6$, and **$\mathbb{F}_7^7$** (both the edge-free linear code $H_5 \oplus H_2 = [7, 4]_7$ across all $3{,}001$ rows at $6.155 \times 10^{-12}$ and 5 random $[7, 3]_7$ codes across all $2{,}446$ admissible rows at $4.077 \times 10^{-11}$).
   - Pairing symmetric-orthogonal scaling with a dense BLAS3 Mehrotra Predictor-Corrector IPM + Phase-I feasibility LP eliminated **all** `status_4` stalls at $d = 6$ and $d = 7$:
     - **$\mathbb{F}_7^6$:** $M_{\mathrm{unc}}(6) = 819.747903$ ($0.614729 \times \vartheta(C_7)^6$, rate $0.574624$), **$M_{\mathrm{cpl}}(6) = 710.676253$** ($0.532936 \times \vartheta(C_7)^6$, rate $0.562395$, $7^3 = 343$ feasible, $7^4 = 2{,}401$ certified infeasible).
     - **$\mathbb{F}_7^7$:** $M_{\mathrm{unc}}(7) = 3{,}291.723176$ ($0.744035 \times \vartheta(C_7)^7$, rate $0.594593$), **$M_{\mathrm{cpl}}(7) = 2{,}842.651147$** ($0.642531 \times \vartheta(C_7)^7$, rate $0.583825$, $7^4 = 2{,}401$ feasible, $7^5 = 16{,}807$ certified infeasible).
   - Conditional $d = 8$ stretch triggered ($74.02\text{ s} < 120\text{ s}$ and $0.744035 < 0.90$) and exited cleanly at the strict $240\text{ s}$ builder cap.

2. **Asymptotic Primal Collapse vs. Genuine Fourier Obstruction (Probe A2 Part 1):**
   - **Sharp Answer:** Although the admissible mass fraction of the $GL_2(\mathbb{F}_7)$-averaged 1D Lovász product measure $Q_{\mathrm{adm}}^0$ converges exponentially to $1$ ($\max_{\ell, s} \mu_{\ell, s} / \vartheta(C_7)^2 = 8.638792 / 11.006916 = 0.784851 < 1$, giving `adm_frac` $= 0.32858$ at $d=5 \to 0.99530$ at $d=25$), **projecting $Q^\varepsilon$ onto $\mathrm{Adm}_2(d)$ DOES NOT yield a feasible Genus-2 primal point for any small $\varepsilon > 0$ — there is a genuine, exponentially growing Fourier obstruction!**
   - Specifically, because $\widehat{a_1}(\pm 1) = \widehat{a_1}(\pm 2) = 0$, the geometric mean of $\widehat{P_2^\varepsilon}(w)$ over the 24 nonzero $\{\pm w\}$ classes is strictly dominated by the bad-slice 2D Fourier transform ($G_{\mathrm{slice}} / G_{\mathrm{main}} = 104.93$ at $\varepsilon = 0.01$, $6.81$ at $\varepsilon = 0.10$, and still $1.4377 > 1$ at $\varepsilon = 0.50$). Consequently, the exact minimum feasible smoothing $\varepsilon_{\min}(d)$ **grows** with $d$ ($0.428193 \to 0.539531 \to 0.624422$ for $d = 5, 6, 7$), driving the feasible projected rate down ($0.356350 \to 0.319819 \to 0.280854$).
   - **Supermultiplicativity & Open Asymptotic Status:** Because $\mathrm{Adm}_2(d_1) \times \mathrm{Adm}_2(d_2) \subseteq \mathrm{Adm}_2(d_1 + d_2)$, $M_{\mathrm{unc}}(d)$ is strictly supermultiplicative ($M_{\mathrm{unc}}(d_1 + d_2) \ge M_{\mathrm{unc}}(d_1) M_{\mathrm{unc}}(d_2)$), so $\Lambda_{\mathrm{G2}} = \lim_{d \to \infty} M_{\mathrm{unc}}(d)^{1/d} = \sup_d M_{\mathrm{unc}}(d)^{1/d}$ exists and satisfies $\Lambda_{\mathrm{G2}} \ge 343^{1/5} \approx 3.214096$ (rate $\ge 0.600000$ vs. $\log_7 \vartheta(C_7) = 0.616299$). While $M_{\mathrm{unc}}(d)/\vartheta(C_7)^d$ rebounded from $0.614729$ ($d=6$) to $0.744035$ ($d=7$) (analogous to $\mathbb{F}_5$ odd $d$: $0.447214 \to 0.741747$), the naive Lovász projection **fails** to prove collapse to $\vartheta(C_7)^d$; whether a non-product primal family collapses $\Lambda_{\mathrm{G2}}$ to $\vartheta(C_7)$ remains open.

3. **Optimal Dual Anatomy & Exact Block-Kronecker No-Go Theorem (Probe A2 Part 2):**
   - Optimal Genus-2 duals on $\mathbb{F}_7^{5,6,7}$ concentrate $> 99.6\%$ of dual mass on **rank-2** dual orbits ($99.65\% \to 99.91\% \to 99.98\%$) and shift progressively onto **admissible** dual orbits ($45.03\% \to 66.15\% \to 76.60\%$), with strictly negative values on $6/97$, $8/529$, and $23/2{,}445$ admissible orbits ($h_{\min} = -603.275$ at $d=7$).
   - **Unconditional No-Go Theorem (All Block Sizes $b \ge 1$):** **NO** finite-block single-term Kronecker-lifted Genus-2 dual $H_{mb} = h_b^{\otimes m}$ (even **without** $GL_2$ or $B_b$ invariance!) can beat $\vartheta(C_7)$ for all $d = mb$. Under $\mathbb{F}_7^\times$-invariance, $(U, 2U) \in \mathrm{Adm}_2(2b)\setminus\{0\}$ forces $h_b(U)^2 \le 0 \implies h_b = h_b(0)\delta_0$ (trivial bound $M_b = 7^b$). Even without invariance, the 48-block concatenation forces $\mathrm{supp}(h_b)\setminus\{0\}$ inside a single bad slice $B_{\ell^*, s^*}^b$ (and on $L_{\ell^*}$ inside $\{0, \pm s_2\}^b$), where the 1D Lovász product witness $P(u,v) = \prod_t a_1(u_t) a_1(v_t)$ vanishes identically, proving $M_b \ge \vartheta(C_7)^b$.

---

## 1. Mandatory Self-Test Gate Results (`probeA1_out.json`)

Every self-test passed with $\ge 10^2\times$ margin before any LP was executed:

| Test Type | Space | Details | Max Error | Threshold | Status |
| :--- | :--- | :--- | :---: | :---: | :---: |
| Involution $\|K^2 - p^{2d}I\|_\infty / p^{2d}$ | $\mathbb{F}_5^2$ | $n_{\mathrm{orb}} = 5$ | $1.819 \times 10^{-16}$ | $< 10^{-10}$ | **PASS** |
| Involution | $\mathbb{F}_5^3$ | $n_{\mathrm{orb}} = 11$ | $6.345 \times 10^{-15}$ | $< 10^{-10}$ | **PASS** |
| Involution | $\mathbb{F}_5^4$ | $n_{\mathrm{orb}} = 27$ | $2.159 \times 10^{-14}$ | $< 10^{-10}$ | **PASS** |
| Involution | $\mathbb{F}_5^5$ | $n_{\mathrm{orb}} = 61$ | $8.880 \times 10^{-14}$ | $< 10^{-10}$ | **PASS** |
| Involution | $\mathbb{F}_5^6$ | $n_{\mathrm{orb}} = 146$ | $1.874 \times 10^{-13}$ | $< 10^{-10}$ | **PASS** |
| Involution | $\mathbb{F}_7^3$ | $n_{\mathrm{orb}} = 15$ | $5.702 \times 10^{-14}$ | $< 10^{-10}$ | **PASS** |
| Involution | $\mathbb{F}_7^4$ | $n_{\mathrm{orb}} = 51$ | $2.910 \times 10^{-13}$ | $< 10^{-10}$ | **PASS** |
| Involution | $\mathbb{F}_7^5$ | $n_{\mathrm{orb}} = 188$ | $4.614 \times 10^{-13}$ | $< 10^{-10}$ | **PASS** |
| Involution | $\mathbb{F}_7^6$ | $n_{\mathrm{orb}} = 765$ | $7.496 \times 10^{-13}$ | $< 10^{-10}$ | **PASS** |
| MacWilliams $K A = p^{2k} B$ | $\mathbb{F}_5^5$ | 3 random $[5, 2]_5$ codes | $2.049 \times 10^{-12}$ | $< 10^{-8}$ | **PASS** |
| MacWilliams | $\mathbb{F}_5^6$ | 3 random $[6, 3]_5$ codes | $3.219 \times 10^{-12}$ | $< 10^{-8}$ | **PASS** |
| MacWilliams | $\mathbb{F}_7^6$ | 3 random $[6, 3]_7$ codes | $1.685 \times 10^{-11}$ | $< 10^{-8}$ | **PASS** |
| MacWilliams (edge-free) | **$\mathbb{F}_7^7$** | $H_5 \oplus H_2 = [7, 4]_7$, all $3{,}001$ rows, `nonadm=0.0` | $6.155 \times 10^{-12}$ | $< 10^{-8}$ | **PASS** |
| MacWilliams (reciprocity) | **$\mathbb{F}_7^7$** | 5 random $[7, 3]_7$ codes, all $2{,}446$ adm rows | $4.077 \times 10^{-11}$ | $< 10^{-8}$ | **PASS** |

---

## 2. Exact Genus-2 MacWilliams LP Scaling (`probeA1_out.json`)

### 2.1 Calibration Baseline: $\mathbb{F}_5^{2..6}$ ($\vartheta(C_5) = \sqrt{5} \approx 2.236068$, true linear rate $= 0.500000$)

| $d$ | $n_{\mathrm{orb}}$ | $n_{\mathrm{adm}}$ | $\vartheta(C_5)^d$ | 1-word $\mathrm{LP}_{\mathrm{lin}}$ | $M_{\mathrm{unc}}$ (`G2_unc`) | $M_{\mathrm{unc}} / \vartheta^d$ | $M_{\mathrm{cpl}}$ (`G2_cpl`) | $M_{\mathrm{cpl}} / \vartheta^d$ | Coupled Rate | True $5^{k_{\max}}$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 2 | 5 | 2 | 5.000000 | 5.000000 | 5.000000 | 1.000000 | 5.000000 | 1.000000 | 0.500000 | 5 ($k=1$) |
| 3 | 11 | 3 | 11.180340 | 10.000000 | 5.000000 | 0.447214 | 5.000000 | 0.447214 | 0.333333 | 5 ($k=1$) |
| 4 | 27 | 7 | 25.000000 | 25.000000 | 25.000000 | 1.000000 | 25.000000 | 1.000000 | 0.500000 | 25 ($k=2$) |
| 5 | 61 | 16 | 55.901699 | 55.000000 | 41.464920 | 0.741747 | 26.444588 | 0.473055 | 0.406981 | 25 ($k=2$) |
| 6 | 146 | 50 | 125.000000 | 125.000000 | 125.000000 | 1.000000 | 125.000000 | 1.000000 | 0.500000 | 125 ($k=3$) |

### 2.2 Target: $\mathbb{F}_7^{3..7}$ ($\vartheta(C_7) = 3.3176672074$, $\log_7 \vartheta(C_7) = 0.6162986961$)

| $d$ | $n_{\mathrm{orb}}$ | $n_{\mathrm{adm}}$ | $\vartheta(C_7)^d$ | 1-word $\mathrm{LP}_{\mathrm{lin}}$ | $M_{\mathrm{unc}}$ (`G2_unc`) | $M_{\mathrm{unc}} / \vartheta^d$ | Unc. Rate | $M_{\mathrm{cpl}}$ (`G2_cpl`) | $M_{\mathrm{cpl}} / \vartheta^d$ | Cpl. Rate | True $7^{k_{\max}}$ | $p^k$ Feasibility |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| 3 | 15 | 5 | 36.517283 | 24.500000 | 7.000000 | 0.191690 | 0.333333 | 7.000000 | 0.191690 | 0.333333 | 7 ($k=1$) | $7^1$: T, $7^2$: F |
| 4 | 51 | 19 | 121.152193 | 92.555556 | 49.000000 | 0.404450 | 0.500000 | 49.000000 | 0.404450 | 0.500000 | 49 ($k=2$) | $7^2$: T, $7^3$: F |
| 5 | 188 | 98 | 401.942659 | 343.000000 | 343.000000 | 0.853356 | 0.600000 | 343.000000 | 0.853356 | 0.600000 | 343 ($k=3$) | $7^3$: T |
| 6 | 765 | 530 | 1333.511977 | 1221.561404 | 819.747903 | 0.614729 | 0.574624 | 710.676253 | 0.532936 | 0.562395 | 343 ($k=3$) | $7^3$: T, $7^4$: F |
| 7 | 3001 | 2446 | 4424.148958 | 4202.508391 | 3291.723176 | 0.744035 | 0.594593 | 2842.651147 | 0.642531 | 0.583825 | 2401 ($k=4$) | $7^4$: T, $7^5$: F |

**Solver Residuals & Timings (ZERO `status_4`):**
- $\mathbb{F}_7^6$: $t_K = 0.979\text{ s}$, $t_{\mathrm{unc}} = 1.967\text{ s}$ (`highs-ipm`, `p_viol` $= 1.38 \times 10^{-13}$, `d_viol` $= 3.70 \times 10^{-12}$, `gap` $= 3.53 \times 10^{-14}$), $t_{\mathrm{cpl}} = 1.608\text{ s}$ (`phase1-mehrotra-blas3`, exact 20-step binary search).
- $\mathbb{F}_7^7$: $t_K = 12.039\text{ s}$, $t_{\mathrm{unc}} = 4.460\text{ s}$ (`mehrotra-blas3(it=27)`, `p_viol` $= 1.58 \times 10^{-14}$, `d_viol` $= 4.82 \times 10^{-10}$, `gap` $= 8.21 \times 10^{-11}$), $t_{\mathrm{cpl}} = 69.497\text{ s}$ (`phase1-mehrotra-blas3`, exact 16-step binary search).
- Conditional $\mathbb{F}_7^8$ stretch: triggered ($d_7$ total case time $74.02\text{ s} < 120\text{ s}$ and ratio $0.744035 < 0.90$), cleanly halted at the $240\text{ s}$ C++ builder cap (`N_combs = 10,518,300`).

---

## 3. Asymptotic Primal Collapse Analysis (`probeA2_out.json` Part 1)

### 3.1 1D Lovász Primal Measure & 24 Bad Slices
The exact 1D Lovász optimal primal vector on $\mathbb{F}_7$ is $a_1(x) = \frac{\cos(\pi/7) + \cos(6\pi x / 7)}{1 + \cos(\pi/7)}$:
- $a_1(0) = 1$, $a_1(\pm 1) = 0$, $a_1(\pm 2) = 0.801938$, $a_1(\pm 3) = 0.356896$, $\sum a_1 = \vartheta(C_7) = 3.317667$.
- 1D Fourier transform: $\widehat{a_1}(0) = 3.317667$, $\widehat{a_1}(\pm 3) = 1.841166$, and **$\widehat{a_1}(\pm 1) = \widehat{a_1}(\pm 2) = 0$**.
- Across all 24 bad slices $(\ell, s) \in \mathbb{P}^1(\mathbb{F}_7) \times \{1, 2, 3\}$:
  - Maximum 1-coordinate bad-slice mass: $\max_{\ell, s} \mu_{\ell, s} = 8.638792$ (achieved at $\ell = (1, 0), s = 2$).
  - Ratio to $\vartheta(C_7)^2 = 11.006916$: **$\rho_{\max} = 0.784851 < 1$** (maximum pairwise intersection ratio across distinct lines: $0.236569$).
  - Consequently, the admissible mass fraction of $Q^0(U) = \mathbb{E}_{g \in GL_2}[a_1^{\otimes 2d}(g U)]$ converges exponentially to $1$: $0.32858$ ($d=5$) $\to 0.48110$ ($d=6$) $\to 0.60131$ ($d=7$) $\to 0.79756$ ($d=10$) $\to 0.94522$ ($d=15$) $\to 0.98409$ ($d=20$) $\to 0.99530$ ($d=25$).

### 3.2 Exact Direct Test Against $K^{(2)}$ ($d = 5, 6, 7$) & Genuine Fourier Obstruction
Despite the admissible mass fraction approaching $1$, **projecting $Q^\varepsilon$ onto $\mathrm{Adm}_2(d)$ fails Fourier nonnegativity violently**:

| $d$ | $\varepsilon = 0$ `adm_frac` | $\varepsilon = 0$ $\min_i B_i^{(2)}$ | $\varepsilon = 0$ `# neg orbits` | Exact $\varepsilon_{\min}(d)$ | Feasible $\sqrt{M(\varepsilon_{\min})}$ | $\sqrt{M} / \vartheta(C_7)^d$ | Feasible Rate |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 5 | 0.32858 | $-1.0501 \times 10^{7}$ | 72 / 188 | 0.428193 | 32.0444 | 0.07972 | 0.356350 |
| 6 | 0.48110 | $-5.1723 \times 10^{8}$ | 380 / 765 | 0.539531 | 41.8477 | 0.03138 | 0.319819 |
| 7 | 0.60131 | $-1.7944 \times 10^{10}$ | 1541 / 3001 | 0.624422 | 45.8611 | 0.01037 | 0.280854 |

Optimizing general 1D even vectors $a_1 = (1, 0, u, v, v, u, 0)$ yields almost identical ceilings ($31.3719$ at $d=5$; $47.7552$ at $d=6$).

**Root Cause (Exact Spectral Obstruction):** Because $\widehat{a_1}(\pm 1) = \widehat{a_1}(\pm 2) = 0$, on $16$ of the $24$ nonzero $\{\pm w\}$ classes in $\mathbb{F}_7^2 \setminus \{0\}$, $\widehat{P_2^\varepsilon}(w) = O(\varepsilon)$ or $O(\varepsilon^2)$, whereas the bad-slice 2D Fourier transform $|\widehat{b_{\ell, s}^\varepsilon}(w)|$ remains $O(1)$:

| $\varepsilon$ | $\vartheta_\varepsilon / \vartheta$ | $G_{\mathrm{main}}(\varepsilon)$ | $G_{\mathrm{slice}}(\varepsilon)$ | $G_{\mathrm{slice}} / G_{\mathrm{main}}$ | $\max \mu / \vartheta_\varepsilon^2$ |
| :---: | :---: | :---: | :---: | :---: | :---: |
| 0.001 | 0.99930 | 0.00061 | 0.93969 | 1542.88 | 0.7849 |
| 0.010 | 0.99301 | 0.00890 | 0.93429 | 104.93 | 0.7855 |
| 0.050 | 0.96507 | 0.05718 | 0.90439 | 15.82 | 0.7882 |
| 0.100 | 0.93014 | 0.12545 | 0.85432 | 6.81 | 0.7918 |
| 0.200 | 0.86028 | 0.26839 | 0.77296 | 2.88 | 0.7999 |
| 0.500 | 0.65071 | 0.66266 | 0.95270 | 1.44 | 0.8347 |

On mixed-zero-column frequencies $W_{\mathrm{mix}}$ (35% zero columns + 65% uniform nonzero columns), each zero column contributes $\mu_{\ell, s} \approx 8.64$ while each nonzero column contributes $G_{\mathrm{slice}} \approx 0.93 \gg G_{\mathrm{main}}$, so the subtracted bad-slice term grows exponentially in magnitude (e.g., $\widehat{Q_{\mathrm{adm}}^{0.01}}(W_{\mathrm{mix}}) = -3.195 \times 10^5$ at $d = 20$), forcing $\varepsilon_{\mathrm{IE}}(d) \to 1$ ($0.9821$ at $d=5 \to 0.9960$ at $d=25$).

---

## 4. Optimal Dual Anatomy & Block-Kronecker No-Go Theorem (`probeA2_out.json` Part 2)

### 4.1 Optimal Dual Mass Breakdown (`G2_unc`)

| Space | $M_{\mathrm{unc}}$ | Rank-0 Frac | Rank-1 Frac | Rank-2 Frac | Adm. Dual Frac | Tight Adm. Orbits | Strictly Neg. Adm. | $\min_{u \in \mathrm{Adm}\setminus\{0\}} h(u)$ | $\frac{|\sum_{\mathrm{Adm}\setminus\{0\}} h|}{\sum_{\mathrm{NonAdm}^+} h}$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $\mathbb{F}_5^4$ | 25.0000 | 0.0000 | 0.0947 | 0.9053 | 0.0000 | 6 / 6 | 0 | $0.000$ | $5.43 \times 10^{-17}$ |
| $\mathbb{F}_5^5$ | 41.4649 | 0.0000 | 0.0279 | 0.9721 | 0.0000 | 15 / 15 | 0 | $0.000$ | $3.62 \times 10^{-16}$ |
| $\mathbb{F}_5^6$ | 125.0000 | 0.0000 | 0.0069 | 0.9931 | 0.0143 | 49 / 49 | 0 | $0.000$ | $8.43 \times 10^{-16}$ |
| $\mathbb{F}_7^5$ | 343.0000 | 0.0000 | 0.0035 | 0.9965 | 0.4503 | 91 / 97 | 6 | $-18.359$ | $0.2373$ |
| $\mathbb{F}_7^6$ | 819.7479 | 0.0000 | 0.0009 | 0.9991 | 0.6615 | 521 / 529 | 8 | $-12.170$ | $0.0118$ |
| $\mathbb{F}_7^7$ | 3291.7232 | 0.0000 | 0.0002 | 0.9998 | 0.7660 | 2422 / 2445 | 23 | $-603.275$ | — (`adm` mode) |

On $\mathbb{F}_5^d$, optimal duals are tight ($h = 0$) on 100% of $\mathrm{Adm}_2\setminus\{0\}$ and put nearly 100% of dual mass on non-admissible dual orbits. On $\mathbb{F}_7^d$, optimal duals shift overwhelmingly onto **rank-2 admissible dual orbits** ($45.03\% \to 66.15\% \to 76.60\%$), deriving their gain below $\vartheta(C_7)^d$ primarily from positive mass on single-line forbidden support ($h_{\max} = 30{,}565.12$ on non-admissible orbits at $d=6$) supplemented by strictly negative values on $23/2{,}445$ admissible orbits at $d=7$ ($h_{\min} = -603.275$).

### 4.2 Exact Block-Kronecker No-Go Theorem (All Block Sizes $b \ge 1$)

**Theorem.** *Let $h_b : \mathbb{F}_7^{2 \times b} \to \mathbb{R}$ be ANY function (not even required to be $GL_2$- or $B_b$-invariant) with $\widehat{h_b} \ge 0$, $h_b(0) > 0$, such that $H_{mb} = h_b^{\otimes m} \le 0$ on $\mathrm{Adm}_2(mb)\setminus\{0\}$ for all $m \ge 1$ (in fact $m \le 48$ suffices). Then:*
1. ***$\mathbb{F}_7^\times$-invariant case:*** *For every $U \ne 0$, $(U, 2U) \in \mathrm{Adm}_2(2b)\setminus\{0\}$, so $0 \ge H_{2b}(U, 2U) = h_b(U) h_b(2U) = h_b(U)^2 \ge 0 \implies h_b(U) = 0$ for all $U \ne 0$. Hence $h_b = h_b(0)\delta_0$, giving the trivial bound $M_b = 7^b$.*
2. ***General (non-equivariant) case:*** *If $\mathrm{supp}(h_b)\setminus\{0\}$ is not contained in a single bad slice $B_{\ell^*, s^*}^b$, picking $U_r \in \mathrm{supp}(h_b) \setminus B_{\ell_r, s_r}^b$ for each of the 24 bad slices yields $W = (U_1, U_1, \dots, U_{24}, U_{24}) \in \mathrm{Adm}_2(48b)\setminus\{0\}$ with $H_{48b}(W) = \prod_{r=1}^{24} h_b(U_r)^2 > 0$, contradiction. Restricting to $L_{\ell^*} = \{\ell^*(U) = 0\}$ similarly forces $\mathrm{supp}(h_b|_{L_{\ell^*}})\setminus\{0\}$ into a single 1D bad class $\{0, \pm s_2\}^b$. After a $GL_2(\mathbb{F}_7)$ change of basis mapping $(\ell^*, s^*) \mapsto ((1,0), 1)$ and $s_2 \mapsto 1$, the Lovász product measure $P(u,v) = \prod_{t=1}^b a_1(u_t) a_1(v_t)$ has $P(0,0)=1$, $\widehat{P} \ge 0$, $\sum P = \vartheta(C_7)^{2b}$, and $P \equiv 0$ on all of $\mathrm{supp}(h_b)\setminus\{0\}$, forcing $h_b(0) \ge \vartheta(C_7)^{2b}$, i.e., $M_b \ge \vartheta(C_7)^b$.*

**Numerical Verification (`probeA2_out.json`):**
- $b = 1$ exact LP over the maximal compatible support $S_{\max}$ ($|S_{\max}| = 16$): $\sqrt{h_1^*(0)} = 3.31766721 = \vartheta(C_7)$ (gap $0.00 \times 10^0$).
- Kronecker square $H_{2b} = (h_b^*)^{\otimes 2}$ of optimal Genus-2 duals on $(U, 2U) \in \mathrm{Adm}_2(2b)\setminus\{0\}$: violates nonpositivity by $+266.7778$ at $b = 3$ and $+18{,}840{,}217.4160$ at $b = 5$.

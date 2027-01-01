# Move 116 Track 2 (`S1 <-> S6` Upper) — Global-Cardinality-Coupled $T_c(I_n)$, $\bar{\eta} \to H_2^{\mathrm{fiber}}$, & Boolean-Fourier Tightness

**Campaign:** Move 116 (`2027-01-01_move116-opusa-n1-h2fiber-global-d6cavities`) · **Parent:** [`M115.T1`](../../2027-01-01_move115-tunneling-h2fiber-wittcarry-opusa/phase1_moves/TRACK1_TUNNELING_H2FIBER_S1_S6.md)  
**Certified Corridor (UNCHANGED):** `3.258858884021` (`Move 101` Ocean, `computer-assisted (exact arithmetic)`) `< Theta(C_7) <= vartheta(C_7) = 3.3176672073940954` (`proved (Lean)`). Lean 4 lower: `3.258840066218353`; `d = 700` `C23`: `3.2588407547461085`. Both `<` and `=` remain **open**.  
**Standalone Verifier:** [`checks/check_track2_global_tc_h2fiber.py`](../checks/check_track2_global_tc_h2fiber.py) (`331` lines) $\to$ [`data/track2_global_tc_h2fiber.json`](../data/track2_global_tc_h2fiber.json) (`PASS`, single-threaded `python3 -B -W error`, `uint8` + bitshift + XOR + `bit_count()` barrier/conflict kernels, `7^d` coordinate FFT `dim <= 500, size <= 250_000`, `allow_nan=False`).

---

## 0. Prior-Art Diagnostic, Broken Assumption, & Implication to $\Theta(C_7)$

Prior-art queries executed prior to formulation:
- `PYTHONDONTWRITEBYTECODE=1 python3 -B scripts/atlas_query.py --search "H2_fiber T_c bar_eta Parseval decoupling"` (`0` hits)
- `PYTHONDONTWRITEBYTECODE=1 python3 -B scripts/archive_search.py "H2_fiber T_c global cardinality PTS32 Shallow Trap A"` (`8` hits: `M111`–`M115`)

- **Closed Bucket & Broken Hidden Assumption (One Sentence):** Breaks the uncoupled `M115.T1.1`/`T1.2`/`T1.4` posture (which applied uniform $\binom{n}{k}$ tube bounds and allowed arbitrary low-rate / non-Boolean counter-models `PTS32`, `I10_sq`, `bundle_1089`, `O4` single-spike) by inserting global near-capacity $|I_n| \ge \vartheta_7^{(1-\delta)n}$ ($\pi_{\mathrm{IS}}(0) = e^{-n g_n}$), the exact Boolean Fourier envelope $\pi_{\mathrm{IS}}(k) \le e^{-n g_n}\tilde{\lambda}(k)$, and the exact $k$-tube Parseval sum $\sum_{|K|=k}\pi_{\mathrm{IS}}(k_K=0) = \mathbb{E}_{\pi_{\mathrm{IS}}}[\binom{n-W(K)}{k}]$.
- **Quantified Implication:** Note first a constant factor in `M115.T1.2`: the exact identity is $\vartheta_7\bar{\eta} + \sum_{r=2}^{n-1}((2u_1)^r - 2u_1)\bar{q}(r) \ge \vartheta_7 - 1 - 4u_1 = 0.09783468$, so zero tunneling forces $\bar{\eta} \ge 0.09783468/\vartheta_7 = 0.02948900$ (both `0.0294890` and `0.0978347` are tested below). Coupling `M115.T1.1` directly to $\pi_{\mathrm{IS}}$ sharpens $T_1$ by **`3.638x`–`4.033x`**, establishes the exact finite-$n$ lower bound $H_2^{\mathrm{fiber}}(I_n) \ge B_{\mathrm{Bool}}(g_n) - O(1/n)$ (`B_Bool(g_Ocean) = 0.00052554`), and eliminates every fixed low-rate counter-model — **while proving via an explicit 2-shell Boolean-admissible PMF** that `(C1)–(C5)` alone still cannot force $H_2^{\mathrm{fiber}} \ge c > 0$ as $g_n \to 0^+$ without physical-space edge exclusion ($A(z)=0$ on $E(C_7^{\boxtimes n})$, i.e. $k_j = \pm 3$ cancellation).

### Executive Claims Table

| Claim ID | Rigor Label | Verified | Headline Finding |
|---|---|---|---|
| **`M116.T2.1`** | `proved (written proof, independently reviewed)` | `true` | **Exact $k$-Tube Parseval Coupling:** $\sum_{|K|=k}\pi_{\mathrm{IS}}(k_K=0) = \mathbb{E}_{\pi_{\mathrm{IS}}}[\binom{n-W(K)}{k}]$ gives $T_k \le A^k B^{n-k}\mathbb{E}[\binom{n-W}{k}]$, sharpening $T_1$ by `3.638x` (`4.0326x` at $\bar{\eta}=0.097835$), shifting $\alpha^*(0)=0.01108921 \to \alpha^*(0.096809)=0.01139600$, and killing all $T_k$ for $W/n > w_{\mathrm{crit}} = 0.87036190$. |
| **`M116.T2.2`** | `proved (written proof, independently reviewed)` | `true` | **Exact Boolean-Fourier Lower Bound $H_2^{\mathrm{fiber}}(I_n) \ge B_{\mathrm{Bool}}(g_n) - \frac{\ln C(\beta)}{n}$:** Asymptotically $B_{\mathrm{Bool}}(g) = \sup_{\beta>0}\frac{g - \ln Z(2+\beta)}{1+\beta} = a_L(g)\ln(1/\tilde{\lambda}_1) \sim \frac{g\ln(1/\tilde{\lambda}_1)}{\ln(1/g)}$ (`max |diff| = 3.37e-11`), exact `0.0` on `C5_2`, `C5_4_KF`, `P13_2`, `P17_2`, and `0.00052554` at `g_Ocean`. |
| **`M116.T2.3`** | `computer-assisted (exact arithmetic)` | `true` | **Global-Cardinality $\delta$-Separation of `(O1)–(O4)`:** $|I_n| \ge \vartheta_7^{(1-\delta)n}$ eliminates `T_MDS(m=3)`, `PTS12`, `I_3`, `I3^a x I10`, `PTS30`, `I10_sq`, `bundle_100`, `PTS32`, `I_33`, and `bundle_1089` for $\delta < 0.02815012$; `f_sharp`, `g_unip4`, and growing-$m$ `T_MDS` over $I_d^*$ survive fixed $\delta$. |
| **`M116.T2.4`** | `refuted` | `true` | **Tightness / Surviving 2-Shell Boolean-Admissible PMF:** Booleanity kills `(O4)`'s single spike, **but** an explicit 2-shell PMF obeys `(C1)–(C5)` (probability, $\pi(0)=e^{-ng}$, Boolean envelope, $\mathbb{E}[W]/n=0.0978347$, Parseval) while achieving $H_2^{\mathrm{fiber}} \to B_{\mathrm{Bool}}(g) \to 0$ as $g \to 0^+$. |

---

## 1. Exact $k$-Tube Parseval Coupling (`M116.T2.1`, `proved`)

For every $\{0,1\}$ independent set $I_n \subseteq C_7^{\boxtimes n}$, let $W(K) := w_1(K) + w_2(K)$ be the number of active coordinates ($k_j \in \{\pm 1, \pm 2\}$) of $K \sim \pi_{\mathrm{IS}}$. Summing `M115.T1.1`'s exact $k$-tube Parseval identity over all $\binom{n}{k}$ subsets $K \subseteq [n]$ of size $k$ counts, for each Fourier mode $k$, the exact number of $k$-subsets inside its $n - W(k)$ zero coordinates:
$$\sum_{|K|=k} \pi_{\mathrm{IS}}(k_K = 0) = \mathbb{E}_{K \sim \pi_{\mathrm{IS}}}\!\left[\binom{n - W(K)}{k}\right].$$
With $A := p_0 u_1^2 \vartheta_7 = 0.48427053$ and $B := 2p_0 = 0.94790492$ (via the unique minimal PSD Loewner majorant $M + (1-2u_1^2)I = 2(I + u_1 A_{C_7})$ from `M115.T1.1`), we obtain the exact coupled bound:
$$T_k(I_n) \le A^k B^{n-k}\,\mathbb{E}_{K \sim \pi_{\mathrm{IS}}}\!\left[\binom{n - W(K)}{k}\right], \qquad e^{-n H_2^{\mathrm{fiber}}} = \sum_{k=0}^n T_k(I_n) \le (A+B)^n\,\mathbb{E}_{\pi_{\mathrm{IS}}}\!\left[\left(\frac{B}{A+B}\right)^{W(K)}\right].$$
1. **Direct $T_1 \leftrightarrow \bar{\eta}$ sharpening (`k = 1`):** Since $\mathbb{E}[n - W(K)] = n(1 - \bar{\eta})$ identically,
   $$T_1(I_n) \le n\,A\,B^{n-1}\,(1 - \bar{\eta}) = 0.484271\,n\,(1 - \bar{\eta})\,0.947905^{n-1}.$$
   Compared with `M115.T1.1`'s `Thm P1.3` asymptotic prefactor $p_0 u_1^2(\vartheta_7-1)\frac{B}{B - p_0(1+2u_1^2)} = 1.761800$, this is **`3.6380x` tighter** at $\bar{\eta}=0$ and **`4.0326x` tighter** at $\bar{\eta} = 0.0978347$ (`0.436892`).
2. **Mode-weight shift of $\alpha^*(w)$ and $w_{\mathrm{crit}}$:** On any mode $K$ with $W(K) = w n$, solving $(1-w)h_2\!\big(\frac{\alpha}{1-w}\big) + \alpha\ln A + (1-\alpha)\ln B = 0$ yields strictly increasing cutoffs:
   - `w = 0.0000`: $\alpha^* = 0.01108921$ (`max_expo = 0.359195`)
   - `w = 0.0295` ($\bar{\eta}_{\min}$): $\alpha^* = 0.01117741$ (`0.347025`)
   - `w = 0.0717` (`I_367`): $\alpha^* = 0.01131144$ (`0.329608`)
   - `w = 0.0968` (`d6_1109`): $\alpha^* = 0.01139600$ (`0.319242`)
   - `w = 0.3000`: $\alpha^* = 0.01225837$ (`0.235386`) · `w = 0.5000`: $\alpha^* = 0.01366887$ (`0.152847`) · `w = 0.8000`: $\alpha^* = 0.02128590$ (`0.029038`)
   - For $w > w_{\mathrm{crit}} := \frac{\ln(A+B)}{\ln((A+B)/B)} = \mathbf{0.87036190}$, the exponent is strictly negative for **all** $k \in [0,n]$.

---

## 2. Exact Boolean-Fourier Lower Bound $B_{\mathrm{Bool}}(g_n)$ (`M116.T2.2`, `proved`)

Let $\tilde{\lambda}_m := p_0(1 + 2u_1\cos\frac{2\pi m}{7})$ ($\tilde{\lambda}_0 = 1$, $\tilde{\lambda}_1 = 0.80193774$, $\tilde{\lambda}_2 = 0.35689587$, $\tilde{\lambda}_3 = 0$), $\tilde{\lambda}(k) := \prod_j \tilde{\lambda}_{k_j}$, and $Z(p) := 1 + 2\tilde{\lambda}_1^p + 2\tilde{\lambda}_2^p$. For **every** $\{0,1\}$ IS $I_n \subseteq C_7^{\boxtimes n}$ with $|I_n| = \vartheta_7^n e^{-n g_n}$:
- $\pi_{\mathrm{IS}}(0) = \frac{|I_n|}{7^n}(1+2u_1)^n = \frac{|I_n|}{\vartheta_7^n} = e^{-n g_n}$.
- Because $\mathbf{1}_{I_n} \ge 0$, $|\widehat{\mathbf{1}_{I_n}}(k)| \le |I_n|$ gives the exact pointwise **Boolean envelope**:
  $$0 \le \pi_{\mathrm{IS}}(k) = \frac{|\widehat{\mathbf{1}_{I_n}}(k)|^2}{|I_n|^2}\,e^{-n g_n}\,\tilde{\lambda}(k) \le e^{-n g_n}\,\tilde{\lambda}(k) \qquad \forall k \in \{0,\pm 1,\pm 2\}^n.$$
- Splitting $e^{-n H_2^{\mathrm{fiber}}} = \sum_k \pi_{\mathrm{IS}}(k)\tilde{\lambda}(k)$ at any threshold $\tau > 0$ and applying Markov's inequality $\mathbf{1}_{\{\tilde{\lambda}(k) \ge \tau\}} \le (\tilde{\lambda}(k)/\tau)^\beta$ ($\beta > 0$) on $\pi_{\mathrm{IS}}(k)\tilde{\lambda}(k) \le e^{-n g_n}\tilde{\lambda}(k)^2$ yields:
  $$e^{-n H_2^{\mathrm{fiber}}} \le \tau + e^{-n g_n}\tau^{-\beta} Z(2+\beta)^n.$$
- Minimizing over $\tau > 0$ gives the exact finite-$n$ theorem ($C(\beta) := \beta^{\frac{1}{1+\beta}} + \beta^{-\frac{\beta}{1+\beta}}$):
  $$H_2^{\mathrm{fiber}}(I_n) \ge \sup_{\beta > 0}\!\left[\frac{g_n - \ln Z(2+\beta)}{1+\beta} - \frac{\ln C(\beta)}{n}\right].$$
- As $n \to \infty$, the supremum $B_{\mathrm{Bool}}(g) := \sup_{\beta > 0}\frac{g - \ln Z(2+\beta)}{1+\beta}$ equals $a_L(g)\ln(1/\tilde{\lambda}_1)$ (where $h_2(a_L) + a_L\ln(2\tilde{\lambda}_1) = g$; verified `max |diff| = 3.365e-11` for $g \in [10^{-4}, 0.10065]$), with small-$g$ asymptotic $B_{\mathrm{Bool}}(g) \sim \frac{g\ln(1/\tilde{\lambda}_1)}{\ln(1/g)}$. (At $d \le 6$, $\frac{\ln C(\beta)}{d}$ pushes the finite-$n$ bound to `0.0`; asymptotically at Ocean gap $g_{\mathrm{Ocean}} = 0.01788479$, $B_{\mathrm{Bool}}(g_{\mathrm{Ocean}}) = 0.00052554 = 2.94\%\,g_{\mathrm{Ocean}}$ vs. `I_367`'s `86.80%`.)

---

## 3. Global-Cardinality Separation (`M116.T2.3`) & Calibration Table

Under $|I_n| \ge \vartheta_7^{(1-\delta)n}$ (i.e., $g_n \le \delta\ln\vartheta_7$), Ocean sits at $\delta_{\mathrm{Ocean}} = 0.01491316$:

| Model | $q, d, M$ | Rate $M^{1/d}$ | $g_n$ | $\delta = g_n/\ln\vartheta_q$ | $H_2^{\mathrm{fiber}}$ | $B_{\mathrm{Bool}}(g_n)$ | $\bar{\eta}$ | $T_0 / T_1 / T_{\ge 2}$ | $T_1^{\text{k-tube ub}}$ |
|---|---|---|---|---|---|---|---|---|---|
| **`I_3`** | `7, 1, 3` | `3.000000` | `0.100650` | `0.083926` | `0.040291` | `0.004072` | `0.095750` | `0.766 / 0.195 / 0.000` | `0.437902` |
| **`I_10`** | `7, 2, 10` | `3.162278` | `0.047969` | `0.039999` | `0.026515` | `0.001666` | `0.082822` | `0.587 / 0.358 / 0.004` | `0.842047` |
| **`I_33`** | `7, 3, 33` | `3.207534` | `0.033759` | `0.028150` | `0.025137` | `0.001100` | `0.082971` | `0.449 / 0.448 / 0.030` | `1.197077` |
| **`I_108`** | `7, 4, 108` | `3.223710` | `0.028729` | `0.023956` | `0.022486` | `0.000911` | `0.090102` | `0.344 / 0.499 / 0.071` | `1.501189` |
| **`I_367`** | `7, 5, 367` | `3.257866` | `0.018190` | `0.015167` | `0.015789` | `0.000536` | `0.071692` | `0.264 / 0.549 / 0.112` | `1.814718` |
| **`d6_1109`** | `7, 6, 1109` | `3.217278` | `0.030726` | `0.025621` | `0.022085` | `0.000986` | `0.096809` | `0.202 / 0.483 / 0.191` | `2.008366` |
| **`bundle_100`** | `7, 4, 100` | `3.162278` | `0.047969` | `0.039999` | `0.030993` | `0.001666` | `0.113293` | `0.344 / 0.434 / 0.105` | `1.462927` |
| **`bundle_1089`** | `7, 6, 1089` | `3.207534` | `0.033759` | `0.028150` | `0.027305` | `0.001100` | `0.112055` | `0.202 / 0.458 / 0.189` | `1.974464` |
| **`PTS30_VFREE_H1`** | `7, 3, 30` | `3.107233` | `0.065529` | `0.054641` | `0.047126` | `0.002418` | `0.152783` | `0.449 / 0.374 / 0.045` | `1.105946` |
| **`PTS32_GLOBAL_LIFT`** | `7, 3, 32` | `3.174802` | `0.044017` | `0.036703` | `0.028092` | `0.001505` | `0.098074` | `0.449 / 0.429 / 0.041` | `1.177361` |
| **`PTS12_AX0_VORTEX`** | `7, 3, 12` | `2.289428` | `0.370960` | `0.309323` | `0.082167` | `0.021959` | `0.322823` | `0.449 / 0.278 / 0.054` | `0.883977` |
| **`T_MDS` (`m=3`)** | `7, 3, 9` | `2.080084` | `0.466854` | `0.389284` | `0.234970` | `0.030492` | `0.698583` | `0.449 / 0.000 / 0.045` | `0.393465` |
| **`I10_sq`** | `7, 4, 100` | `3.162278` | `0.047969` | `0.039999` | `0.026515` | `0.001666` | `0.082822` | `0.344 / 0.419 / 0.136` | `1.513199` |
| **`I3_x_I10`** | `7, 3, 30` | `3.107233` | `0.065529` | `0.054641` | `0.031107` | `0.002418` | `0.087131` | `0.449 / 0.388 / 0.074` | `1.191646` |
| **`C5_2`, `C5_4_KF`** | `5, 2/4` | `2.236068` | `0.000000` | `0.000000` | `0.000000` | `0.000000` | — | exact `0.0 = 0.0` | — |
| **`P13_2`, `P17_2`** | `13/17, 2` | `sqrt(p)` | `0.000000` | `0.000000` | `0.000000` | `0.000000` | — | `max|psi-1| = 0.0` | — |
| **`C5_tree5/7/9`** | `5, 5/7/9` | `50^{1/5}..` | `0.0223..0.0124` | — | `0.0082..0.0046` | `0.0015..0.0008` | — | `H2 >= B_Bool` | — |
| **`C9_3_I64`** | `9, 3, 64` | `4.000000` | `0.086198` | `0.058539` | `0.036138` | — | — | `pi_0 = 0.772136` | — |

- **`I3^a x I10` family:** `a=1,2,4,6` give rates `3.107233, 3.080070, 3.053146, 3.039772` ($\delta = 0.054641, 0.061963, 0.069284, 0.072944$) — all eliminated once $\delta < 0.054641$.
- **Surviving fixed-$\delta$ models:** `f_sharp` ($M_n = \vartheta_7^{n-1}$, $g_n = \frac{\ln\vartheta_7}{n} \to 0$) and `g_unip4` ($g_n = 0$ exact) survive $\delta$ and are killed only by Booleanity ($\sum \pi_f = 0.8630 < 1$) and `M115.T1.2`. Growing-$m$ `T_MDS` over $I_d^*$ has rate $|I_d^*|^{(m-1)/(md)} \to \Theta(C_7)$, surviving any $\delta > \frac{\ln(\vartheta_7/\Theta(C_7))}{\ln\vartheta_7}$ with $U_3 = \emptyset$.
- **A3 calibration controls:** `selftest = PASS`, `W32.3 = PASS`, `Haemers G_27 rank = 7`, `P13_2`/`P17_2` `max|psi-1| = 0.0`, `C5_2`/`C5_4_KF` `H2 = B_Bool = 0.0`, `C5_tree5/7/9` `H2 >= B_Bool`, `C9_3_I64` verified.

---

## 4. Tightness: Surviving 2-Shell Boolean-Admissible PMF (`M116.T2.4`, `refuted`)

Booleanity kills `(O4)`'s single spike ($\pi(k^*) = 0.10 \not\le 0.90\tilde{\lambda}_1^n$). **However**, construct the explicit 2-shell PMF on $\{0,\pm 1,\pm 2\}^n$ with $\pi(0) = e^{-n g}$:
- **Shell $L$:** mass $p_L = (1 - e^{-ng}) - p_H$ supported on $w_1 = k_L, w_2 = 0$ ($\binom{n}{k_L}2^{k_L}\tilde{\lambda}_1^{k_L} \ge e^{ng}$), proportional to $\tilde{\lambda}_1^{k_L}$.
- **Shell $H$:** mass $p_H = \frac{\bar{\eta} - (1-e^{-ng})k_L/n}{1 - k_L/n}$ supported uniformly on $w_1 = n, w_2 = 0$.

| $n$ | $g$ | $\bar{\eta}_{\text{target}}$ | $k_L$ | $p_L$ | $p_H$ | $\max\frac{\pi_L}{e^{-ng}\tilde{\lambda}}$ | $\max\frac{\pi_H}{e^{-ng}\tilde{\lambda}}$ | Parseval exp$/n$ ($\le 0.746648$) | $H_2^{\mathrm{mix}}$ | $B_{\mathrm{Bool}}(g)$ |
|---|---|---|---|---|---|---|---|---|---|---|
| `2000` | `0.01788479` | `0.0978347` | `6` | `0.904880` | `0.095120` | `0.002063` | `0.000` | `0.219548` | `0.000712` | `0.000526` |
| `2000` | `0.01788479` | `0.0294890` | `6` | `0.973431` | `0.026569` | `0.002219` | `0.000` | `0.218910` | `0.000676` | `0.000526` |
| `5000` | `0.00500000` | `0.0978347` | `3` | `0.902707` | `0.097293` | `0.756656` | `0.000` | `0.220258` | `0.000153` | `0.000123` |
| `20000` | `0.00100000` | `0.0978347` | `2` | `0.902256` | `0.097744` | `0.850883` | `0.000` | `0.220608` | `0.000027` | `0.000021` |

Every `(C1)–(C5)` constraint holds ($\sum\pi=1$, $\pi(0)=e^{-ng}$, Boolean envelope $\le 1$, $\frac{1}{n}\mathbb{E}[W]=\bar{\eta}$, Parseval $\mathbb{E}[1/\tilde{\lambda}] \le (7/\vartheta_7)^n = e^{0.746648n}$), **and** $H_2^{\mathrm{mix}} \to B_{\mathrm{Bool}}(g) \to 0$ as $g \to 0^+$. Thus adding global cardinality and Booleanity *does* yield the sharp lower bound $B_{\mathrm{Bool}}(g_n)$, but **cannot** close $\Theta(C_7) < \vartheta_7$ without the physical-space edge-exclusion condition $A(z) = 0$ on $E(C_7^{\boxtimes n})$ (the $k_j = \pm 3$ spectral cancellation; note that tight `C5_2^m` places $1 - 5^{-m} \to 100\%$ of $\mathbf{1}_{I_n}$'s $L^2$ energy on $k_j = \pm 2$).

## 5. Reproduction

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  python3 -B -W error research/08_open_exploration/2027-01-01_move116-opusa-n1-h2fiber-global-d6cavities/checks/check_track2_global_tc_h2fiber.py
```

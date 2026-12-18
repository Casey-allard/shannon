# Stage 26 Cycle 14 — Dual Track Report (`dual-theorist`, Option `14-B1` & `14-A1` Cross-Lift)

**Status:** **5/5 Theorems Certified in 50-Digit `mpmath.iv(50)` (`ALL_CERTIFIED = True`, `7.60s`) & Independently Audited (`7/7 ALL_PASS`, `65`-digit zero-shared-code verifier, `0.18s`, `-B -W error`, `CUDA_VISIBLE_DEVICES=""`, `Vast.ai = NO-GO`).**

- **Master Certifier:** [certify_cycle14_dual.py](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/cycle14_quorum/certify_cycle14_dual.py) $\to$ [cycle14_dual_cert_out.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/cycle14_quorum/cycle14_dual_cert_out.json)
- **Zero-Shared-Code Verifier:** [verify_cycle14_dual.py](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/cycle14_quorum/verify_cycle14_dual.py) (`7/7 ALL_PASS`)
- **Primal Boss Suite Independently Replayed:** [forge14b_3block_anticlosure_bosses.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle14_quorum/forge14b_3block_anticlosure_bosses.json) (`14/14` raw matrices verified; **`118 / 118`** cumulative Stage 26 strict 4-pair kills!)

---

## Executive Breakthrough Summary

Cycle 14 Dual Track (`Option 14-B1` — attacking the sole remaining `11.76%` $\Delta_2$ signed island toward full $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$, plus `Option 14-A1` cross-lift) delivers **three unconditional structural theorems**, **one exact raw-matrix boss certification**, and **two sharp diagnostic kills** that re-architect the linear endgame around **Schrijver's Quotient-$\vartheta'(G_M)$**:

1. **Unconditional 6-Line Edmonds Matroid Union + Intersection Theorem (`Thm S26-C14-1A`):** Every edge-free linear code $U = \ker H \subseteq \mathbb{F}_7^n$ of rate $R > 1/2$ reduces (via its minimum-blocklength shortened subcode $U' = U_A$ of rate $R' \ge R$) to a simultaneous 3-block normal form $H' = [I_{d'} \mid M^T \mid N^T]$ with $M \in \mathrm{GL}_{d'}(\mathbb{F}_7)$, $L_0(M) = 1$, **AND full column rank $\operatorname{rk}(N^T) = m_3' = \frac{2R'-1}{1-R'} d'$**, unconditionally forcing $|Z(M)| \ge 3^{m_3'} - 1 = \mathbf{1.94638163^{d'}} - 1$ (`0.27805452^{d'}`, upgrading the `0.217463^d` floor).
2. **Exact 5-Line Schrijver Pushforward Reduction (`Thm S26-C14-1B` — ZERO SLACK at $R_\vartheta$!):** Pushing forward the nonnegative Lovász-$\overline{C_7}$ kernel $\psi_*^{\otimes m_3'}$ ($\psi_*(0)=1, \psi_*(\pm 1)=a_*$) along the linear homomorphism $N^T : C_7^{\boxtimes m_3'} \to \overline{G_M}$ proves unconditionally:
   $$\mathbf{\vartheta(\overline{C_7})^{m_3'} \;\le\; \vartheta'(G_M) \;\le\; \vartheta(G_M) \;\le\; \left(\frac{\vartheta(C_7)^2}{7}\right)^{d'} = 1.5724165284^{d'}}$$
   with **exact zero slack** at $R = R_\vartheta$ ($\vartheta(\overline{C_7})^{m_3'/d'} \equiv \vartheta(C_7)^2/7$ to $50+$ digits!). Consequently, **proving ANY uniform exponential contraction $\vartheta'(G_M) \le (1-\delta)^d (\vartheta^2/7)^d$ across $L_0(M)=1$ matrices immediately proves full $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$!**
3. **Exhaustive LP-Free `904 / 904` $\mathrm{GL}_2(\mathbb{F}_7)$ Algebraic Seal (`Thm S26-C14-2`):** Across ALL `2,016` matrices in $\mathrm{GL}_2(\mathbb{F}_7)$, `904` satisfy $L_0(M) = 1$: `456` have $Z(M) = \emptyset$ ($\vartheta' = \vartheta = 1$), and **ALL `448 / 448`** remaining matrices admit an explicit 1-mode homomorphism $\xi_M \cdot Z(M) \subseteq \{\pm r_M\} \pmod 7$ with closed-form dual kernel $\nu_{\overline{C_7}}(r) = (1 + 2 a_* \cos(2\pi r/7))/7$, proving $\vartheta'(G_M) \le \vartheta(G_M) \le \vartheta(\overline{C_7}) = 2.109916264 = 1.452555^2$ with **zero LP solver dependency**. By strong-product multiplicativity, **EVERY $2 \times 2$ block-diagonal $M = \bigoplus_{i=1}^k M_i$ — EVEN WITH AN ARBITRARY DENSE COUPLED 3RD BLOCK $N^T$ AND ZERO `EF[5,3]_7` SUBCODES — is unconditionally capped at $m_3 \le d/2$ and rate $R \le 3/5 = 0.600000 < 0.616299 = R_\vartheta$!**
4. **Crown Adversarial Boss Lock & Honest `d = 1..5` Scaling Red-Team (`Thm S26-C14-2` & `Thm S26-C14-3`):**
   - On `@primal-architect`'s Crown Boss **`CyclicIrredZeroEF53_d4_n10`** (`[10,6]_7`, **0 shortened `EF[5,3]_7` subcodes**, immune to `Thm C10-5` peeling!), Lovász $\vartheta(G_M) = 4.63802$ has slack, while **Schrijver $\vartheta'(G_M) = 4.45174664 = \vartheta(\overline{C_7})^2$ EXACTLY locks `m_3 <= 2.0000`**! On **`IrredShear_d5_n12`**, Schrijver $\vartheta'(G_M) = 5.27832$ (`1.39476^5`) crushes `m_3 <= 2.2281 < 3.0310`!
   - **Honest Red-Team Finding (Anti-Wishful-Thinking):** Running adversarial simulated annealing in `d = 3, 4, 5` reveals that $\max_{L_0(M)=1} \vartheta'(G_M)^{1/d}$ grows monotonically across small dimensions: **`1.000000` ($d=1$) $\to$ `1.452555` ($d=2$, exact) $\to$ `1.498574` ($d=3$) $\to$ `1.521248` ($d=4$) $\to$ `1.523329` ($d=5$, `8.202911^{1/5}`)** vs `1.572417` (`-3.12%` gap, STILL certifying `m_3 <= 2.8186 < 3` even at `94.4x` additive closure enrichment!). Thus closing $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$ via $\vartheta'(G_M)$ requires proving a uniform non-product $S_M$-dual bound beating $f_0 = \mu_{a_*} * M^T \mu_{a_*}$ for arbitrary $d \to \infty$, or combining $\vartheta'(G_M)$ with higher-order additive anti-closure!

---

## Certified Theorems (`Thm S26-C14-1` through `Thm S26-C14-5`)

### `Thm S26-C14-1`: Unconditional 6-Line Edmonds 3-Block Theorem, 5-Line Schrijver Pushforward, & 1-Line Parseval Unification

**Complete 6-Line Proof of `Thm S26-C14-1A` (Edmonds Matroid Union + Intersection):**
Let $U = \ker H \subseteq \mathbb{F}_7^n$ be any edge-free linear code of rate $R > 1/2$, and let $U' = U_A = \ker(H|_A)$ ($A \subseteq [n]$) be a minimum-blocklength nonempty shortened subcode with rate $R' \ge R > 1/2$ ($n' = |A| = 2d' + m_3'$, $d' = \operatorname{rk}(H|_A)$, $m_3' \ge 1$).
1. *Two disjoint bases ($\operatorname{rk}_{\mathcal{M}\vee\mathcal{M}}(A) = 2d'$):* If a proper flat $F \subsetneq A$ of rank $r < d'$ violated Edmonds' condition, i.e. $s := |A \setminus F| < 2(d' - r)$, then $F = \emptyset$ contradicts $n' > 2d'$, while $F \neq \emptyset$ yields $R_F - R' = \frac{n'(d'-r) - d' s}{n'(n'-s)} > \frac{(n'-2d')(d'-r)}{n'(n'-s)} > 0$, contradicting minimality of $|A|$.
2. *Simultaneous 3-partition with linearly independent $B_3$ ($\operatorname{rk}(N^T) = m_3'$):* For every $Y \subseteq A$, $U_Y$ is edge-free in $C_7^{\boxtimes |Y|}$, so Lovász's bound gives $|Y| - \operatorname{rk}(Y) \le R_\vartheta |Y| < \frac{2}{3}|Y| \implies |Y| \le 3\operatorname{rk}(Y)$ (certified in `iv(50)`: $\frac{1}{1 - R_\vartheta} \in [2.606193906, 2.606193907] < 3$). By Edmonds' Matroid Intersection Theorem on $\mathcal{M}$ and $(\mathcal{M}\vee\mathcal{M})^*$, a common independent set $B_3$ of size $m_3'$ (leaving $A \setminus B_3 = B_1 \sqcup B_2$ a base of $\mathcal{M}\vee\mathcal{M}$) exists iff $\forall X \subseteq A$, $\operatorname{rk}_{\mathcal{M}}(X) + (m_3' - |X| + \operatorname{rk}_{\mathcal{M}\vee\mathcal{M}}(X)) \ge m_3'$, which by the Matroid Union rank formula reduces to $\forall Y \subseteq X \subseteq A$, $|Y| \le \operatorname{rk}_{\mathcal{M}}(X) + 2\operatorname{rk}_{\mathcal{M}}(Y)$ — immediately implied by $|Y| \le 3\operatorname{rk}_{\mathcal{M}}(Y)$. $\square$

**Complete 5-Line Proof of `Thm S26-C14-1B` (Schrijver Pushforward Reduction):**
Let $\psi_*(0)=1, \psi_*(\pm 1)=a_* = \frac{1}{2\cos(\pi/7)}$ (zero elsewhere) be the nonnegative optimal primal Lovász/Schrijver function of $\overline{C_7}$ ($\sum_r \psi_*(r) = 1+2a_* = \vartheta(\overline{C_7})$, $\widehat{\psi_*} \ge 0$). Define $g(a) := \sum_{z \in \{-1,0,1\}^{m_3'} : N^T z = a} \prod_{k=1}^{m_3'} \psi_*(z_k)$ on $\mathbb{F}_7^{d'}$. Because $U'$ is edge-free ($L_0(U') = 1$ and $N^T(\{-1,0,1\}^{m_3'}\setminus\{0\}) \subseteq Z(M)$): (i) $\operatorname{supp}(g) \subseteq \{0\} \cup Z(M)$, (ii) $g(0) = 1$, (iii) $g(a) \ge 0$ everywhere, (iv) $\hat{g}(\xi) = \prod_{k=1}^{m_3'} \widehat{\psi_*}((N\xi)_k) \ge 0$, and (v) $\sum_a g(a) = \vartheta(\overline{C_7})^{m_3'}$. Meanwhile the product kernel $f_0 = \mu_{a_*}^{\otimes d'} * M^T \mu_{a_*}^{\otimes d'}$ is dual-feasible for $\vartheta(G_M)$ with $7^{d'} f_0(0) = (\vartheta(C_7)^2/7)^{d'}$. Thus:
$$\vartheta(\overline{C_7})^{m_3'} \;\le\; \vartheta'(G_M) \;\le\; \vartheta(G_M) \;\le\; \left(\frac{\vartheta(C_7)^2}{7}\right)^{d'}. \qquad \square$$

**Exact 50-Digit `iv(50)` Constants & Parseval Unification (`Thm S26-C14-1C/D`):**

| Quantity / Identity | Certified 50-Digit `iv(50)` Value | Significance |
| :--- | :--- | :--- |
| $\vartheta(C_7)$, $\vartheta(\overline{C_7}) = 7/\vartheta(C_7)$ | `3.3176672073940954`, `2.1099162641747425` | Exact Lovász dual pair |
| $m_3/d = (2R_\vartheta - 1)/(1 - R_\vartheta)$ | `0.6061939060977827` | Exact 3rd-block ratio at $R_\vartheta$ |
| Edmonds hole floor $3^{m_3/d}$ (`|Z|/7^d`) | `1.9463816300950060` (`0.278054518585^d`) | Upgrades `0.217463^d` unconditionally |
| Zero-slack Schrijver threshold $\vartheta^2/7 \equiv \vartheta(\overline{C_7})^{m_3/d}$ | `1.5724165284305022` (err `< 1e-45`) | Exact $\Theta_{\mathrm{lin}}(C_7) = \vartheta(C_7)$ barrier |
| Parseval (i) Zero-Surplus $\mu_{a_*}$ on $N^T$ | $(\vartheta(C_7)/7^R)^n$ $\to$ **`1.000000^n`** at $R_\vartheta$ | Exact `EF[5,3]_7` err `< 1e-45` |
| Parseval (ii) All-Nonneg `Cay` ($\cos^2$ on $N^T$) | `1.0329636794112789^d` at $R_\vartheta$ | `Cay_nz / Cay_Haar` 100% code-independent |
| Parseval (iii) Signed $\psi_2 \equiv$ Spatial $\mu_2$ | `0.3840429432601917^n` at $R_\vartheta$ | Exact `EF[5,3]_7` spatial == spectral `< 1e-45` |
| Permanent `#104` $M_3$ 4-Pair Regression | `0.8262262806853978 != 0.8147046884172542` | All 4 valid pairs agree `< 1e-45`; wrong pair `-0.01152` |

---

### `Thm S26-C14-2`: Exhaustive LP-Free `904 / 904` $\mathrm{GL}_2(\mathbb{F}_7)$ Seal & Adversarial `d = 1..5` Landscape

- **Exhaustive `d = 2` Certificate (`ZERO` LP Solver Dependency):** Over all `2,016` matrices in $\mathrm{GL}_2(\mathbb{F}_7)$, exactly `904` satisfy $L_0(M) = 1$, with `|Z(M)|` histogram `{0: 456, 2: 192, 4: 96, 6: 64, 8: 96}`:
  - `456 / 456` with $|Z(M)| = 0$: $\vartheta'(G_M) = \vartheta(G_M) = 1$.
  - `448 / 448` with $|Z(M)| > 0$: EVERY matrix admits an explicit nonzero $\xi_M \in \mathbb{F}_7^2$ with $\xi_M \cdot Z(M) \subseteq \{\pm r_M\} \pmod 7$ (`0` failures!), so $f_M(a) = \frac{1}{7} \nu_{\overline{C_7}}(r_M^{-1} \xi_M \cdot a)$ with $\nu_{\overline{C_7}}(r) = \frac{1 + 2 a_* \cos(2\pi r/7)}{7}$ satisfies $\operatorname{supp}(f_M) \subseteq S_M$, $\widehat{f_M} \ge 0$, $\widehat{f_M}(0) = 1$, and $49 f_M(0) = \vartheta(\overline{C_7}) = 2.1099162641747425$.
  - **Asymptotic Block-$2 \times 2$ Seal:** For every $M = \bigoplus_{i=1}^k M_i$ ($M_i \in \mathrm{GL}_2(\mathbb{F}_7)$, $L_0(M_i)=1$) and **ANY** dense coupled $N^T \in \mathbb{F}_7^{2k \times m_3}$, $\vartheta(\overline{C_7})^{m_3} \le \vartheta'(G_M) \le \prod_{i=1}^k \vartheta(G_{M_i}) \le \vartheta(\overline{C_7})^k \implies m_3 \le k = d/2 \implies R \le 3/5$ ($7^{3/5} = 3.21409585 < 3.31766721$).

- **Honest Adversarial Scaling Landscape (`d = 1..5`, Max Schrijver $\vartheta'(G_M)^{1/d}$ Found via Exhaustive/SA Search):**

| Dimension / Extremizer | `|Z(M)|` | $\vartheta'(G_M)$ | $\vartheta'(G_M)^{1/d}$ | $\vartheta(G_M)^{1/d}$ | Gap Below `1.572417` | Certified $m_3 \le$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `d=1` Exhaustive (`4/4`, `M=[[2]]`) | `0` | `1.000000` | `1.000000` | `1.000000` | `36.40%` | `0.0000` |
| `d=2` Exhaustive (`904/904`, `EF53`) | `8` | `2.109916` | `1.452555` | `1.452555` | `7.62%` | `1.0000` |
| `d=3` SA Extremizer (`4,319` + 2k SA) | `44` | `3.365386` | `1.498574` | `1.501887` | `4.70%` | `1.6253` |
| `d=4` SA Extremizer (`1,300` + SA) | `266` | `5.355504` | `1.521248` | `1.533332` | `3.25%` | `2.2475` |
| `d=5` SA Extremizer (FFT cutting-plane) | `222` | `8.202911` | `1.523329` | — | `3.12%` | `2.8186` (`< 3`!) |

*Diagnostic Takeaway:* Even on `d=5` SA's `94.4x`-additively-enriched extremizer (`101` closure pairs inside `|Z| = 222`), exact Schrijver $\vartheta'(G_M) = 8.202911$ certifies `m_3 <= 2.8186 < 3` without backtracking; however, the monotone growth `1.000 -> 1.453 -> 1.499 -> 1.521 -> 1.5233` shows that proving $\sup_{d, L_0=1} \vartheta'(G_M)^{1/d} < 1.572417$ for all $d \to \infty$ requires a genuine non-product $S_M$-dual construction (allowing $f(a) < 0$ on $Z(M)$!) that uniformly beats $f_0 = \mu_{a_*} * M^T \mu_{a_*}$.

---

### `Thm S26-C14-3`: Complete Independent Raw-Matrix Replay of ALL `14 / 14` Primal `forge14b` Bosses (`118 / 118` Cumulative Kills)

Every one of `@primal-architect`'s `14` coupled 3-block linear bosses (`n = 5..25`, `d = 2..10`) was replayed strictly from raw `(H, M, N)` in `certify_cycle14_dual.py` and re-verified independently in `verify_cycle14_dual.py`:
- **14 / 14** verified $L_0(M) = 1$, $\operatorname{rk}(N^T) = m_3$, and killed strictly under `#104` 4-pair `Thm S26-C13-1` Lemma 1–3 (`r >= 2..5`, `rk(M - PD) <= 8r`, `ub_L123 < 1`, exact 4-pair $F \in [0.216, 0.728]$ verified for all `d <= 6`), raising the Stage 26 cumulative strict 4-pair kill count to **`104 + 14 = 118 / 118`**!
- **All `d <= 5` Bosses (`8 / 8`) Independently Certified on Schrijver $\vartheta'(G_M)$, `Cay`, `P_V'(A_2) == 0` (`rel_err < 1e-11`), & Signed $\psi_2$ Parity:**

| Boss Name | `[n, k]` | `d, m_3` | `|Z|` | $\vartheta'(G_M)$ | $\vartheta'(G_M)^{1/d}$ | $m_3^{\mathrm{ub}}(\vartheta')$ | `Odd3%` | `m2/m4/m6` (unif) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `EF53_Baseline_d2_n5` | `[5,3]` | `2, 1` | `8` | `2.10992` | `1.45256` | `1.0000` | `100.0%` | `0.686 / 0.668 / 0.755` |
| `EF53_BlockDiag_d4_n10` | `[10,6]` | `4, 2` | `720` | `4.45175` | `1.45256` | `2.0000` | `66.9%` | `1.039 / 1.564 / 2.811` |
| `ShearCoupled_EF53_d4_n10_A` | `[10,6]` | `4, 2` | `538` | `4.97085` | `1.49316` | `2.1477` | `70.9%` | `0.932 / 1.139 / 1.616` |
| `ShearCoupled_EF53_d4_n10_B` | `[10,6]` | `4, 2` | `534` | `4.86094` | `1.48484` | `2.1178` | `69.9%` | `0.945 / 1.191 / 1.738` |
| `IrredCoupled_d3_n7` | `[7,4]` | `3, 1` | `34` | `3.31767` | `1.49146` | `1.6062` | `75.6%` | `0.729 / 0.713 / 0.780` |
| `CyclicIrred_d3_n7` | `[7,4]` | `3, 1` | `48` | `2.10992` | `1.28259` | `1.0000` | `69.7%` | `0.786 / 0.786 / 0.862` |
| **`CyclicIrredZeroEF53_d4_n10`** (`0` EF53!) | `[10,6]` | `4, 2` | `218` | **`4.45175`** | **`1.45256`** | **`2.0000`** | **`80.7%`** | `0.830 / 0.891 / 1.085` |
| **`IrredShear_d5_n12`** (`0` EF53!) | `[12,7]` | `5, 2` | `1110` | **`5.27832`** | **`1.39476`** | **`2.2281`** | `64.6%` | `0.878 / 0.992 / 1.276` |

*(Higher-dimensional bosses `ShearCoupled_EF53_d6/d8/d10` and `IrredShear_d6/d7/d8` all pass exact $L_0(M)=1$, $\operatorname{rk}(N^T)=m_3$, and strict 4-pair `Thm S26-C13-1` Lemma 1–3 kills `ub_L123 in [0.9666, 0.9798] < 1`, with exact 4-pair $F(M, q_{\mathrm{dual}}) = 0.245862$ on `ShearCoupled_d6` and `0.216666` on `IrredShear_d6`.)*

---

### `Thm S26-C14-4`: Sharp Diagnostic Anatomy of Higher Central Moments, Signed Variance, & $P_V^{(k)}(A_2) = 0$

1. **Exact Kill of Two-Sided Even Central Moments ($2k = 4, 6$) for Hole-Packing:** On `CyclicIrredZeroEF53_d4_n10`, while the 2nd central moment decays across ALL three weights (`m2^{1/4} = 0.830` uniform, `0.953` $\mu_{a_*}$, `0.886` $\mu_{A_2}$), heavy right-tail collision spikes (`max = 3.29x` uniform, `6.11x` $\mu_{a_*}$, `3.66x` $\mu_{A_2}$) cause **exponential blowup** in higher even moments (`m4^{1/4} = 1.293`, `m6^{1/4} = 2.191` under $\mu_{a_*}$; `m4^{1/4} = 1.017`, `m6^{1/4} = 1.366` under $\mu_{A_2}$; `m6^{1/4} = 1.085` even uniformly!). By contrast, the **one-sided Laplace tilt** $\mathbb{E}[e^{-\lambda r_M(a)}] \ge |Z(M)|/7^d$ suppresses right-tail spikes cleanly (`0.1303` at $\lambda = 2$, `0.6008^4`, vs exact `|Z|/7^4 = 0.0908`).
2. **Exact 50-Digit $\Delta_2$ Island Signed Variance Anatomy:** At the `11.76%` island peak `(0.29, 0.32, 0.39)`, unsigned 1st-moment surplus is **`+0.026564693117 > 0`** (sealing ALL unsigned tilts), while the signed 2nd-moment headroom is **`R_rand - 2 R_need = -0.144054679644 < 0`**, and the global random-code variance of $\sum_{v \in V \setminus \{0\}} \widehat{\psi_2}(v)$ decays exponentially as **`0.775769337382^n`** (`7^{-0.13047881 n} -> 0`) — proving that any edge-free code achieving $-1$ signed sum MUST exhibit exponentially coherent odd-parity bias (matching `80.7%` odd mass on `CyclicIrredZeroEF53_d4_n10`).
3. **Exact $P_V^{(k)}(A_2) \equiv 0$ Linear-Code Hierarchy:** Since $P_V(t) = \sum_{v \in V} \prod_{j=1}^n (1 + 2t\cos(2\pi v_j/7)) \equiv 7^d$ identically on every edge-free linear code, every derivative $P_V^{(k)}(A_2) = 0$ vanishes identically (verified to `rel_err < 1e-11` for $k=1$ coupling $n_2=0$ and $n_2=1$ shells on all `d <= 5` bosses).

---

### `Thm S26-C14-5`: Option `14-A1` Cross-Lift (50-Digit Three-Temperature Visibility Law & `K14-1`–`K14-2` Seals)

| Constant / Law | Certified 50-Digit `iv(50)` Interval | Role in Option `14-A1` / `K14` |
| :--- | :--- | :--- |
| Keller $t = 1/2$ volume base $2\vartheta(C_7)/7$ | `0.9479049163983130` | Exponential void dilution (vs `1.000` on $C_5$) |
| Keller $t = 1/2$ void deficit $\ln(7/(2\vartheta))$ | `0.0535010809153099` | Exact $C_7$ vs $C_5$ Keller-tiling gap |
| Lovász $t = a_*$ weight $p_* = \frac{2a_*}{1+2a_*}$ | `0.5260475418008435` | `D_KL(1/2 \|\| p_*) = 0.001358793516` |
| Signed $t = A_2$ weight $p_2 = \frac{2A_2}{1+2A_2}$ | `0.8179819029877929` | `D_KL(p_2 \|\| 1/2) = 0.218707313870` |
| `K14-2` Exact $\mathbb{E}_u[\|C_u\|]\cdot\vartheta(\overline{C_7})$ | **`3.0000000000000000`** (`< 3.317667`) | Exact algebraic seal of naive $G_{\mathrm{cov}}(C)$ |
| `K14-1` Exact quiet-triple bound $3 a_*^2$ | **`0.9239355851097124 < 1`** | Exact seal of fixed-$k$ Helly-2 quiet-tuple SDPs |

---

## Next-Cycle Vector (Cycle 15 Dual North Star)

To finish **full unconditional $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$** across the sole remaining `11.76%` $\Delta_2$ island, Cycle 14 pinpoints **ONE crystal-clear target**:
- **Construct a non-product Schrijver dual kernel $f$ on $\mathbb{F}_7^d$** ($\hat{f}(0)=1$, $\hat{f} \ge 0$, $f(a) \le 0$ on $Z(M)$!) **beating $f_0 = \mu_{a_*} * M^T \mu_{a_*}$ by $(1-\delta)^d$ uniformly across all $L_0(M)=1$ matrices** (exploiting Schrijver's key freedom $f(a) < 0$ on $Z(M)$ that locked `CyclicIrredZeroEF53_d4_n10` to `4.45175` while Lovász failed!), **OR** prove that high-$\vartheta'(G_M)$ matrices (like `d5_SA_eval10` with `94.4x` closure enrichment yet `0` valid `m_3 = 3` ternary cubes!) are obstructed by a **3-point / ternary-cube higher-order Delsarte / Lasserre relaxation** on $G_M$!

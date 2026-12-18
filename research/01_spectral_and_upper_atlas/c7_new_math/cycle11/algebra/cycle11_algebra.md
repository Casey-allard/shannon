# Cycle 11 Algebra Report (`@inventor-algebra`) — Char-0 $k=3$ Audit, Boolean Cyclotomic Leakage Dichotomy & Contact Moment Ideals

**Verification Script:** [`verify_cycle11_algebra.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle11/algebra/verify_cycle11_algebra.py) (`3.28s`, `1T / 2 GiB prlimit`, `-B -u -W error`, exit `0`, zero warnings, zero `__pycache__`)  
**Results JSON:** [`cycle11_algebra_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle11/algebra/cycle11_algebra_results.json)  
**Coder Cross-Checks:** [`probe_contact_graph_and_n1_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle11/coder/probe_contact_graph_and_n1_results.json) (`max_err = 2.44e-15` across all 9 benchmark targets) & [`probe_dual_vrana_and_q36_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle11/coder/probe_dual_vrana_and_q36_results.json) (`127/127` maximal bicliques matched)

---

## §1. Target A(a) — $k=3$ Non-Symmetric Minrank (`r = 36` Char-0 Audit)

**Status Summary (`alert_le_36 = False`):**
1. **Characteristic-0 (`Q, R, C`) Baseline (`>= 36`):** Orbit `#503` decoupled `4v + 8v + 15v` blocks (`verify_cycle10_algebra`) give `d = 0` `Q-GB = ['1']` in `0.044s + 0.075s` (for `B1, B2`) + Cycle 10 `6.0s` (for `B3_15V`), proving $\operatorname{minrk}_{\mathbb{Q},\mathbb{R},\mathbb{C}}(C_7^{\boxtimes 3}) \ge 36$. Fast checks show:
   - `ORB503_B3_15V` is `d = 1` feasible over $\mathbb{F}_2$ (`OPTIMAL`, `0.0127s`);
   - The `30` vertices decoupled from `B1 + B2 + B3_15V` are `d = 0` feasible over $\mathbb{F}_2$ (`OPTIMAL`, `0.0146s`);
   - No orbit among all `1,016` size-33 orbits of $C_7^{\boxtimes 3}$ decomposes its full $V \setminus I$ into $\ge 3$ connected decoupled components, and maximal `|{v: |NI[v]|==1}| <= 9` (`#577, #535, #528, #503`).
2. **All Small Finite Fields (`>= 37`):** Orbit `#601` (`8v + 8v + 19v_d1`, `I33` supports `6 + 6 + 11`) already proves $\operatorname{minrk}_{\mathbb{F}_p}(C_7^{\boxtimes 3}) \ge 37$ for $p \in \{2, 3, 5, 7\}$ (`5.0s` in Cycle 10).
3. **Why Char-0 `36 -> 37` Exceeds the `< 15s` Budget:** On `ORB601_B3_19V`, `B1` (`0.122s`) and `B2` (`0.096s`) give `Q-GB = ['1']`, and `ORB601_B3_19V` itself gives `d = 0` `Q-GB = ['1']` in `2.32s`. However, `ORB601_B3_19V` has `127` maximal bicliques (`0` killed by universal `k <= 4` propagation, confirmed independently in [`probe_dual_vrana_and_q36_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle11/coder/probe_dual_vrana_and_q36_results.json)), is $\mathbb{F}_2$-minimal (`19 -> 19`), and hits timeout over $\mathbb{F}_{11}$ (`3.01s UNKNOWN`). Since `1`-copy and fixed-$n=3$ fitting ranks remain permanently sealed above $3.317667$ (`37^{1/3} = 3.3322`), closing `36 -> 37` over $\mathbb{Q}$ via `127` multi-second GB calls is retired from `< 15s` cycle time unless a $\le 14$-vertex $d=1$ core is discovered.

---

## §2. Target A(b-1) — Boolean Cyclotomic Leakage Dichotomy on $\mathbb{Z}_7^n$

Let $\mathbf{1}_I = c_0 \mathbf{1} + h_{\mathcal{P}} + h_{\mathcal{N}}$ be the orthogonal Fourier decomposition on $\mathbb{Z}_7^n$ ($c_0 = |I|/7^n$), where:
- $\mathcal{P} = \{0, \pm 1, \pm 2\}^n \setminus \{0\}$ (`c_3(u) = 0`, eigenvalues $\lambda(u) = \prod_{j=1}^n \lambda_1(u_j) > 0$ of $M_{\mathrm{dual}}(7)^{\otimes n}$),
- $\mathcal{N} = \{u \in \mathbb{Z}_7^n : c_3(u) \ge 1\}$ (`\lambda(u) = 0`),
- $\mathcal{P}_1 = \{u \in \mathcal{P} : \operatorname{wt}(u) = 1\}$, $\mathcal{N}_1 = \{u \in \mathcal{N} : \operatorname{wt}(u) = 1\}$.

### Theorem A11.1 (Exact Parseval / Integrality Obstruction & Boolean Identities)
For every nonempty independent set $I \subset V(C_7^{\boxtimes n})$:
1. **Parseval Normalization Identity:** Since $(M_{\mathrm{dual}}^{\otimes n})|_{I \times I} = I_{|I|}$ identically,
   $$\mathrm{wh}[0] + \frac{e_{\lambda,\mathcal{P}}}{|I|} = 1, \qquad \mathrm{wh}[0] := \frac{|I|}{\vartheta_7^n}, \qquad \frac{e_{\lambda,\mathcal{P}}}{|I|} := \sum_{u \in \mathcal{P}} \lambda(u) \frac{|\widehat{\mathbf{1}_I}(u)|^2}{7^n |I|}.$$
2. **Unconditional Non-Vanishing of $h_{\mathcal{P}}$ for ALL Independent Sets:** The minimal polynomial of $\vartheta_7$ over $\mathbb{Q}$ is $x^3 + 7x^2 - 49x + 49$ (roots `[-11.59179, 1.27413, 3.31767]`), so $\vartheta_7^n \notin \mathbb{Q}$ for all $n \ge 1$. Hence $e_{\lambda,\mathcal{P}} > 0$ and **$h_{\mathcal{P}}(\mathbf{1}_I) \not\equiv 0$ unconditionally for every $n \ge 1$ and every nonempty independent set $I \subset C_7^{\boxtimes n}$**.
3. **Exact Boolean $\mathcal{P}$-Projection Equation ($\mathbf{1}_I^2 = \mathbf{1}_I$):** Verified to `< 2.3e-16` across all 9 benchmark targets:
   $$c_0 + \frac{\|h_{\mathcal{P}}\|_2^2}{|I|} + \frac{\|h_{\mathcal{N}}\|_2^2}{|I|} = 1, \qquad \Pi_{\mathcal{P}}(h_{\mathcal{N}}^2) + 2\Pi_{\mathcal{P}}(h_{\mathcal{P}} h_{\mathcal{N}}) + \Pi_{\mathcal{P}}(h_{\mathcal{P}}^2) = (1 - 2c_0) h_{\mathcal{P}}.$$
   Moreover, because $\mathcal{P} \cup \{0\} = \{0,\pm 1,\pm 2\}^n$ is a Cartesian product, $c_0 + \|h_{\mathcal{P}}\|_2^2/|I|$ **factorizes exactly** under tensor products (`0.272567^2 = 0.074293 = 0.041649 + 0.032644` on `PROD_C7_sq^2(100)`).

### Theorem A11.2 (Continuous vs Boolean $\Pi_{\mathcal{P}}(h_{\mathcal{N}}^2)$ Dichotomy & $\mathbb{Z}_7^2$ Tomography)
1. **Non-Boolean Continuous Signals:** Without Booleanity, $\min \|\Pi_{\mathcal{P}}(h_{\mathcal{N}}^2)\|_2^2 / \|h_{\mathcal{N}}\|_2^4$ equals $1/14 = 0.071429$ at $n=1$, but collapses by destructive interference to $\le 5.78 \times 10^{-6}$ at $n=2$ and $\le 3.34 \times 10^{-5}$ at $n=3$.
2. **Exact $\mathbb{Z}_7^2$ Boolean Impossibility:** In $\mathbb{P}^{n-1}(\mathbb{F}_7)$, the fraction of projective lines avoiding $\mathcal{P}_n = \{0,\pm 1,\pm 2\}^n$ is **`0/1` ($n=1$)**, **`0/8` ($n=2$)**, **`8/57 = 14.04%` ($n=3$)**, and **`128/400 = 32.00%` ($n=4$)**.
   - At $n=2$, **every one of the $8$ directions in $\mathbb{P}^1(\mathbb{F}_7)$ meets $\mathcal{P}_2$**; by irreducibility of $\Phi_7(z)$, $h_{\mathcal{P}}(\mathbf{1}_S) \equiv 0$ forces constant line sums $|S|/7$ along all $56$ lines of $\mathbb{Z}_7^2$, which CP-SAT proves **`INFEASIBLE`** for $|S| \in \{7, 14, 21\}$ (and by complementation $\{28, 35, 42\}$). Thus **no nontrivial subset $S \subset \mathbb{Z}_7^2$ at all has $h_{\mathcal{P}} \equiv 0$**.
   - At $n=3$, non-independent plane waves orthogonal to the `8` $\mathcal{P}_3$-avoiding directions (e.g. $H = \{x + 2y + 3z \equiv 0\}$, $|H|=49$, `49` edges) DO satisfy $h_{\mathcal{P}}(\mathbf{1}_H) \equiv 0$ (`6.07e-33`), proving that for $n \ge 3$ Booleanity alone no longer suffices without the independence constraint `wh[0] + e_{lam,P}/|I| = 1`.
3. **$\mathcal{N}_1 + \mathcal{N}_1 \to \mathcal{P}_1$ vs Full $\mathcal{N} + \mathcal{N} \to \mathcal{P}$ Scaling & Exhaustive Bounds:**
   Weight-1 null self-leakage $\mathcal{N}_1 + \mathcal{N}_1 \to \mathcal{P}_1$ collapses exponentially (`8.67e-5 -> 1.57e-7 -> 1.36e-10 -> 9.61e-12` on `C7_sq .. C7_p5`), whereas full high-weight leakage `leak_P = ||Pi_P(h_N^2)||_2^2 / |I|` persists across all optimal $C_7$ independent sets (`0.04111..0.04778`, `0.04418` on `C7_p5`), vs `0.00000` on `C5_sq, C5_p4`:
   - **All 200 size-10 IS of $C_7^{\boxtimes 2}$ (with $0 \in I$):** `||hP||^2/N in [0.06746, 0.08954]`, `leak_P in [0.04111, 0.04696]`.
   - **All 1,016 orbits of $C_7^{\boxtimes 3}(33)$:** `||hP||^2/N in [0.05022, 0.07744]`, `leak_P in [0.03639, 0.04677]`.

| Witness | $c_0$ | $\mathrm{wh}[0]$ | $\|h_{\mathcal{P}}\|_2^2/|I|$ | $\mathrm{leak}_{\mathcal{P}}$ | $\mathcal{N}_1\to\mathcal{P}_1$ | $\overline{\kappa}_2/n$ | $\overline{\kappa}_3/n$ | $\kappa_2\%$ | $d_{\mathrm{non}}=2$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `C5_sq(5)` | `0.20000` | `1.00000` | `0.00000` | `0.00000` | `0.00e+00` | `0.55279` | `0.00000` | `100.0%` | `0.00000` |
| `C5_p4(25)` | `0.04000` | `1.00000` | `0.00000` | `0.00000` | `0.00e+00` | `0.55279` | `0.00000` | `100.0%` | `+2.44458` |
| `{0}xC5_sq(5)` | `0.04000` | `0.44721` | `0.08000` | `0.05645` | `1.28e-04` | `0.36852` | `0.00000` | `100.0%` | `0.00000` |
| `C7_sq(10)` | `0.20408` | `0.90852` | `0.06849` | `0.04111` | `8.67e-05` | `0.41835` | `0.19742` | `67.9%` | `+0.47243` |
| `PROD_C7_sq^2(100)` | `0.04165` | `0.82541` | `0.03264` | `0.02717` | `1.47e-06` | `0.41835` | `0.19742` | `67.9%` | `+3.97816` |
| `{0}xC7_sq(10)` | `0.02915` | `0.27384` | `0.16554` | `0.09260` | `4.98e-05` | `0.27890` | `0.13161` | `67.9%` | `+0.47243` |
| `C7_cube(33)` | `0.09621` | `0.90368` | `0.06668` | `0.04243` | `1.57e-07` | `0.41035` | `0.20527` | `66.7%` | `+1.55439` |
| `C7_p4(108)` | `0.04498` | `0.89144` | `0.06797` | `0.04778` | `1.36e-10` | `0.40761` | `0.20087` | `67.0%` | `+3.21411` |
| `C7_p5(367)` | `0.02184` | `0.91307` | `0.05819` | `0.04418` | `9.61e-12` | `0.41896` | `0.20793` | `66.8%` | `+5.49744` |

---

## §3. Target A(b-2) — Contact Moment Ideals, $(A^{(2)} - A^{(3)})$ Split & `Rule #1` Audit

### Theorem A11.3 (Exact 1st & 2nd-Order Contact Identities & Distance-2/3 Asymmetry)
1. Verified to `< 2.5e-15` vs [`probe_contact_graph_and_n1_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle11/coder/probe_contact_graph_and_n1_results.json):
   $$\frac{1}{n}\mathbb{E}_{p_I}[w] = \left(1 - \frac{1}{\vartheta_m}\right) - \frac{\overline{\kappa}_2 + \overline{\kappa}_3}{n}, \qquad \mathbb{E}_{p_I}[w(w-1)] = n(n-1)\alpha^2 + (\text{1-non-edge}) + \frac{2}{\vartheta_m^2}\mathbb{E}_{x \in I}\!\sum_{y: d_{\mathrm{non}}=2} c_1^{d_{\mathrm{adj}}(x,y)}.$$
2. **Spectral $(A^{(2)} - A^{(3)})$ Asymmetry:** On $C_7$, $A^{(2)} - A^{(3)}$ has DFT eigenvalues **`[0.0, +1.356896, -3.048917, +1.692021, +1.692021, -3.048917, +1.356896]`**, assigning opposite-sign weights to $\pm 1$ vs $\pm 2$ modes. Across all optimal $C_7$ sets ($n = 2..5$), Distance-2 contacts carry `66.7%–67.9%` of weighted contact mass (`~2/3`), while `mean_c2_P / n` in $h_{\mathcal{P}}$ climbs from `0.6095` (`C7_cube`) to `0.7108` (`C7_p5`).

### Theorem A11.4 (`Rule #1` Audit: Why 2-Point Delsarte + $|\widehat{\mathbf{1}_I}| \le |I|$ Still Locks at $\vartheta_7^n$)
Solving the exact Lee-scheme Delsarte LP on $\mathbb{Z}_7^n$ ($n=1..5$) with the linear Booleanity constraint $0 \le |\widehat{\mathbf{1}_I}(u)|^2 \le |I|^2$ (`w(u) <= w(0)`) yields **`opt = 3.317667^n` identically (`3.317667, 11.006916, 36.517283, 121.152193, 401.942659`)**, with **exact optimal 2-point spectrum `opt_hP2_over_N = 0.0` (`h_P == 0`)**!
- **Mathematical Diagnostic:** Every 2-point Delsarte / Lovász SDP (even with $|\widehat{\mathbf{1}_I}(u)| \le |I|$) ignores the **3-point convolution identity** $\Pi_{\mathcal{P}}(h_{\mathcal{N}}^2 + 2h_{\mathcal{P}}h_{\mathcal{N}} + h_{\mathcal{P}}^2) = (1 - 2c_0) h_{\mathcal{P}}$ (`Thm A11.1`), allowing $w_{\mathrm{opt}}$ to set $h_{\mathcal{P}} \equiv 0$ and $\mathrm{wh}[0] = 1$.
- **`Rule #1` Honesty:** While `Thm A11.1–A11.2` force $h_{\mathcal{P}} \neq 0$ for every finite-$n$ independent set and $\mathrm{leak}_{\mathcal{P}} \approx 0.044$ at $n=2..5$, proving an **asymptotic** lower bound $e_{\lambda,\mathcal{P}}/|I| \ge c > 0$ ($\mathrm{wh}[0] \le e^{-cn}$ as $n \to \infty$) from the 3-point identity + $L_{\mathrm{contact}} \succeq 0$ remains **OPEN**.

---

## §4. Gate Scorecard (`benchmark_kit.py`, `Rule #1` Calibrated)

| Invariant | `G1` ($C_5$) | `G2` ($C_7 \boxtimes \overline{C_7} \ge 7$) | `G3` ($\boxtimes$-Submult) | `G4` ($< 3.317667$) |
| :--- | :---: | :---: | :---: | :---: |
| `Cycle11_BooleanCyclotomicContactIdeal` | **PASS** (`2.236068`) | **PASS** (`7.000000`) | **PASS** | **OPEN** (`3.317667`, `Rule #1`) |

---

## §5. Concrete Cycle 12 Mathematical Mutations & Cross-Pollination Bridges

1. **Mutation M11.1 (3-Point Lasserre / Triple-Fourier Ideal over Lee Association Scheme):** Add the **linearized 3-point correlation matrix** $M_3(u, v) := \mathbb{E}_x[\widehat{f}(u)\widehat{f}(v)\overline{\widehat{f}(u+v)}]$ (`M_3(u, -u) = |\widehat{f}(u)|^2`, $M_3 \succeq 0$ in the Lee scheme of $\mathbb{Z}_7^n$, enforced on $\mathcal{N} \times \mathcal{N} \to \mathcal{P}$) directly into the Lee-scheme SDP for $n=1..5$, testing whether forcing $M_3$ PSD drops `opt^{1/n}` strictly below `3.317667` (`Rule #1` asymptotic test across $n$!).
2. **Mutation M11.2 (Spectral Weighting of $\lambda_1(\pm 2) = 0.75302$ via $W_{c,2} - W_{c,3}$):** Look at `mean_c2_P / n` rising to `0.7108` on `C7_p5` (just below the break-even `c2/n = 0.7248` where $\lambda(u) \le 1$!). Couple $\mathbf{1}_I^2 = \mathbf{1}_I$ on low-weight $\mathcal{P}$ modes with the $L_{\mathrm{contact}}$ second-moment bound $\mathbb{E}[w(w-1)]$ to bound the maximum possible shift of $h_{\mathcal{P}}$ mass into high-`c_2` modes.
3. **Cross-Pollination Bridges:**
   - **To `@inventor-packing` & `@inventor-sift`:** Combines directly with `L_contact >= 0` (`Thm P11-1A`) and `corr(k2_share, leak_P) = -0.8584` (`Thm S11.2`): in `Thm A11.1`, `e_{lam,P}/|I| = 1 - wh[0]` IS the global deficit `E[w]/n + mean_kappa/n - alpha = 0` integrated against $M_{\mathrm{dual}}^{\otimes n}$, while `c2/n` controls why `||h_P||^2/|I|` converts to `e_{lam,P}/|I|`.
   - **To `@inventor-banach`:** Opposite-sign eigenvalues of `A2 - A3` (`[0, +1.3569, -3.0489, +1.6920]`) match the opposite-sign Dist-2 (`-0.2494`) vs Dist-3 (`+0.0890`) `M_sig/r` split in `Thm B11.2` (`#552`).
   - **To `@lab-coder`:** Cycle 12 target = Lee-scheme **3-point PSD triple-Fourier SDP** (`M_3(u,v)`) on $\mathbb{Z}_7^n$ ($n=1..4$) testing whether coupling $\mathcal{N} \times \mathcal{N} \to \mathcal{P}$ breaks `opt = 3.317667^n` where 2-point Delsarte + $|\widehat{\mathbf{1}_I}| \le |I|$ (`Thm A11.4`) failed.

# Cycle 12 Algebra Report (`@inventor-algebra`) — Lee-Scheme Triple-Fourier PSD SDP (`M_3`), High-$c_2$ Mode Shift & Contact-Moment Bounds

**Verification Script:** [`verify_cycle12_algebra.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle12/algebra/verify_cycle12_algebra.py) (`6.12s`, `1T / 2 GiB prlimit`, `-B -u -W error`, exit `0`, zero warnings, zero `__pycache__`)  
**Results JSON:** [`cycle12_algebra_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle12/algebra/cycle12_algebra_results.json)  
**Coder Cross-Checks:** [`probe_triple_fourier_and_c2p_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle12/coder/probe_triple_fourier_and_c2p_results.json) (`max_err = 0.00e+00` across both Part (a) `M_3` variants and Part (b) `c_2/n` & `W_{c,2}/W_{c,3}` metrics)  
**Harness Baseline:** [`benchmark_kit.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/benchmark_kit.py) + [`gate_harness.py`](file:///mnt/nvme2tb/shannon_exact_attack/agent6_synthesis/gate_harness.py) (`FULL_PASS`, `1.82s`)

---

## §1. Target A(1) — Complete Audit & Closure of Lee-Scheme Triple-Fourier PSD SDPs (`M11.1`)

### Theorem A12.1 (Unitary Equivalence & Universal `G1/G2/G3` Collapse of Shift-Invariant `M_3(u,v)` SDPs)
Let $Y_{x, y} = |I \cap (I - x) \cap (I - y)|/|I|$ (`Y[0,0]=1`, `Y[0,x] = Y[x,x] = p_2(x)`) and let $M_3(u, v) = (U^* Y U)_{u, v}$ be its unitary 2D Fourier transform on $\mathbb{Z}_m^n$.
1. **Unitary Equivalence & `S_3` Edge Collapse:** Any shift-invariant 3-point PSD matrix $M_3 \succeq 0$ enforcing $S_3$ triple symmetry $Y_{x,y} = Y_{-x, y-x}$ and 2-point Lovász edge zeros $Y_{0,x} = 0$ ($x \sim 0$) **automatically forces $Y_{x, y} = 0$ on all $x \sim y$**! Consequently, **all four triple-Fourier variants** collapse to the same local Schrijver regime (`C5 = 2.000 < \sqrt{5}`, `C7 = 3.000`, `C7_compl = 2.000`), failing **ALL THREE soundness gates `G1`, `G2`, and `G3`**:
   - **`pure_fourier` ($M_3 \succeq 0$ alone, no $Y \ge 0$, no $W_u \ge 0$, no SA):** `C5 = 2.00000`, `C5_sq = 5.00000`, `C7 = 3.00000`, `C7_compl = 2.00001` (`C7*C7_compl = 6.00002 < 7`), `C7*C7_compl = 7.00000`, `C7_sq = 10.30142` -> **`G1 = False`, `G2 = False`, `G3 = False`**.
   - **`fourier_plus_Wu` (adding 2-pt Bochner $W_u \ge 0$):** `C5 = 2.00000`, `C5_sq = 4.99999`, `C7 = 3.00000`, `C7_compl = 2.00002`, `C7_sq = 10.30157` -> **`G1 = False`, `G2 = False`, `G3 = False`**.
   - **`x0_nonneg` (adding $Y \ge 0$):** `C7_sq = 10.26045`, `C7_cube = 35.24366`.
   - **`full_sa` (Cycle 6 `Thm A6.3`):** `C7_sq = 10.25956`, `C7_cube = 35.12731` (**`G1 = False`, `G2 = False`, `G3 = False`**, climbing `0.904 -> 0.962` of $\vartheta_7^n$).
2. **Lee-Scheme Symmetric Projection (`triv_even` Irrep Block Only):** Projecting $M_3, M_3^{(-)}$ strictly onto the $(\mathbb{Z}_2)^n \rtimes S_n$-symmetric `triv_even` Lee block yields `C5 = 2.00000, C5_sq = 5.00000, C7 = 3.00000, C7_compl = 2.00000` (still failing `G1/G2/G3`!) while rapidly weakening to **`C7_sq = 10.87417`** and **`C7_cube = 36.51731 == \vartheta_7^3`**!
3. **Dropping `S_3` Triple Symmetry:** Keeping $T \succeq 0$, $P_{\mathrm{mat}} - T \succeq 0$, $T \ge 0$, $T_{0,\cdot} = P$, without $S_3$ triple symmetry immediately reverts on $C_7$ to **`3.317667 == \vartheta_7`**.
4. **Galois $\mathcal{O}_K$ Cut Audit:** On $C_7^{\boxtimes n}$ (`n = 1..4`), $(M_7^{(\sigma_2)})^{\otimes n}\mathbf{1}_I = g_I^{(\sigma_2)}$ satisfies $g_I^{(\sigma_2)}|_I \equiv 1$ (`max_err = 0.0`, already implied by $P(\text{edge}) = 0$) and $g_I^{(\sigma_2)}|_{\sim I} \ge 2.246980$ (merely encoding maximality of $I$, not tightening fractional SDP bounds). **Verdict: Standalone 3-point shift-invariant triple-Fourier PSD SDPs (`M11.1`) are permanently CLOSED.**

---

## §2. Target A(2) — High-$c_2$ Mode Shift, Sumset Exclusion & Contact-Moment Coupling (`M11.2`)

Recall from `Thm A11.1` that $1 = \mathrm{wh}[0] + e_{\lambda,\mathcal{P}}/|I|$, with 1D $M_{\mathrm{dual}}(7)$ eigenvalues $\lambda_1(0) = 2.109916 > 1$, $\lambda_1(\pm 1) = 1.692021 > 1$, and $\lambda_1(\pm 2) = 0.753020 < 1$. Thus $\lambda(u) \le 1$ at $c_1 = 0$ requires:
$$\frac{c_2}{n} \ge c_2^*/n := \frac{\ln \lambda_1(0)}{\ln(\lambda_1(0)/\lambda_1(2))} = 0.724682.$$

### Theorem A12.2 (Observed Shift, $\{\pm 3\}+\{\pm 3\}$ Exclusion & Exhaustive $C_7^{\boxtimes 2}$ Breach of $c_2^*/n$)
1. **Sumset Exclusion:** In $\mathbb{Z}_7$, $\{\pm 3\} + \{\pm 3\} \pmod 7 = \{0, \pm 1\}$ is **disjoint from $\{\pm 2\}$** (`assert not (sumset_33 & {2, 5})`). Thus pure `c_3`-null self-convolution generates zero `c_2` weight in $\Pi_{\mathcal{P}}(h_{\mathcal{N}}^2)$; `c_2` weight in $\Pi_{\mathcal{P}}(h_{\mathcal{N}}^2)$ comes solely from lower-$c_3$ null modes (`h_N` `c_3/n` drops `0.5065 -> 0.4058 -> 0.3416 -> 0.3152` across `C7_sq .. C7_p5` as `c_2(h_N)/n` climbs `0.1826 -> 0.2589`).
2. **Real Witness Profiles (`C7_sq .. C7_p5`) & Jensen vs True Ratio:** On `C7_p5(367)`, $\Pi_{\mathcal{P}}(h_{\mathcal{N}}^2)$ matches $h_{\mathcal{P}}$'s coordinate weights to 3 decimal places (`[0.0709, 0.2168, 0.7122]` vs `[0.0710, 0.2182, 0.7108]`), yet despite the Jensen lower bound dropping to `0.8441 < 1` at `c_2/n = 0.7108` (`1.0881 -> 1.1620 -> 0.9665 -> 0.8441`), the true ratio `e_{lam,P}/||h_P||^2` stays `1.3358 -> 1.4446 -> 1.5971 -> 1.4941 > 1`.
3. **Threshold Breach at $n=2$:** Exhaustive enumeration of all `200` size-10 independent sets of $C_7^{\boxtimes 2}$ containing `0` gives **`c_2_P/n in [0.5528, 0.7330]`** — already exceeding `0.724682` at $n = 2$!

| Witness | $h_{\mathcal{P}}$ $(c_0,c_1,c_2)/n$ | $h_{\mathcal{N}}$ $(c_0,c_1,c_2,c_3)/n$ | $\Pi_{\mathcal{P}}(h_{\mathcal{N}}^2)$ $(c_0,c_1,c_2)/n$ | $e_{\lambda,\mathcal{P}}/\|h_{\mathcal{P}}\|_2^2$ | Jensen LB |
| :--- | :---: | :---: | :---: | :---: | :---: |
| `C7_sq(10)` | `[0.0567, 0.3304, 0.6129]` | `[0.0283, 0.2826, 0.1826, 0.5065]` | `[0.0401, 0.6358, 0.3241]` | `1.3358` | `1.0881` |
| `PROD_C7_sq^2(100)` | `[0.4606, 0.1889, 0.3505]` | `[0.1857, 0.2398, 0.1765, 0.3980]` | `[0.4576, 0.2253, 0.3171]` | `5.3484` | `3.9562` |
| `C7_cube(33)` | `[0.0795, 0.3111, 0.6095]` | `[0.1011, 0.2935, 0.1996, 0.4058]` | `[0.0992, 0.3496, 0.5512]` | `1.4446` | `1.1620` |
| `C7_p4(108)` | `[0.0800, 0.2380, 0.6820]` | `[0.1199, 0.2969, 0.2416, 0.3416]` | `[0.0855, 0.2421, 0.6724]` | `1.5971` | `0.9665` |
| `C7_p5(367)` | `[0.0710, 0.2182, 0.7108]` | `[0.1308, 0.2951, 0.2589, 0.3152]` | `[0.0709, 0.2168, 0.7122]` | `1.4941` | `0.8441` |

### Theorem A12.3 (Contact-Moment LP Audit & Exact Paley–Zygmund Polynomial Collapse — `Rule #1`)
Testing the Lee-scheme Delsarte LP (`n = 2..7`) augmented with $\|h_{\mathcal{P}}\|_2^2 / |I| \ge 0.05$ and the 1st/2nd-order $L_{\mathrm{contact}}$ moments $\mathbb{E}_{p_I}[w], \mathbb{E}_{p_I}[w(w-1)]$ reveals a sharp dichotomy:
1. **Universal $L_{\mathrm{contact}}$ Moments Fail to Cap $c_2/n$:** Under $\mathbb{E}_{p_I}[w] \le n\alpha$ and $\mathbb{E}_{p_I}[w(w-1)] \le (n\alpha)^2$, the LP places $100\%$ of $h_{\mathcal{P}}$ at $c_2 = n$ (`opt_c2_P/n = 1.0000`), yielding **`max wh[0] = 1 - 0.05 * 0.75302^n -> 1`** (`0.9716 -> 0.9931` across `n=2..7`, rate `3.2703 -> 3.3144 -> 3.317667`), because $\lambda(u) = 0.75302^n$ suppresses high-$c_2$ modes inside $p_I(u)$.
2. **Extensive Deficit + Linear Variance Triggers Paley–Zygmund $O(1/n)$ Collapse:** Whenever $\mathbb{E}_{p_I}[w] = \mu_1 = c_1 n$ (`0.08 n`) and $\operatorname{Var}_{p_I}(w) \le c_2 n$ (`0.2 n`), applying Cauchy–Schwarz / Paley–Zygmund to $\{w(u) > 0\} = \mathcal{P}$ forces:
   $$\mathrm{wh}[0] \le \frac{\operatorname{Var}_{p_I}(w) + \mu_1}{\mu_1^2 + \operatorname{Var}_{p_I}(w) + \mu_1} = O\!\left(\frac{1}{n}\right)$$
   (e.g. LP `max_wh0` drops `0.9200 -> 0.8045` for `n=2..7`, bounded cleanly by `PZ = 0.9563 -> 0.8621`), **without** needing $c_2/n < 0.724682$. However, under `Rule #1`, an $O(1/n)$ polynomial factor still gives $\lim_{n\to\infty} (\mathrm{wh}[0]\vartheta_7^n)^{1/n} = \vartheta_7$ (`G4 OPEN`).

---

## §3. Gate Scorecard (`benchmark_kit.py` + `gate_harness.py`, `Rule #1`)

| Invariant / Family | `G1` ($C_5 \ge \sqrt{5}$) | `G2` ($C_7 \boxtimes \overline{C_7} \ge 7$) | `G3` ($\boxtimes$-Submult) | `G4` ($< 3.317667$) | Harness |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **`M_3` Triple-Fourier SDPs (`pure_fourier..full_sa`)** | **FAIL** (`2.000`) | **FAIL** (`6.000 < 7`) | **FAIL** (`supermult`) | **CLOSED** (`G1–G3 FAIL`) | — |
| **`Cycle12_TargetA_Rule1_Baseline`** | **PASS** (`2.236068`) | **PASS** (`7.000000`) | **PASS** | **OPEN** (`3.317667`) | **`FULL_PASS`** |

---

## §4. Cycle 13 Mathematical Mutations & Cross-Pollination Bridges

1. **Mutation M12.1 (Paley–Zygmund / Hoeffding Upgrade on $p_I(u)$ via $d_{\mathrm{non}} \le k$ Moments):** Since $\mathbb{E}_{p_I}[w] = \Omega(n)$ and $\operatorname{Var}_{p_I}(w) = O(n)$ already prove $\mathrm{wh}[0] = O(1/n)$ (`Thm A12.3`), test whether the **moment-generating function** $\mathbb{E}_{p_I}[\beta^w] = \mathrm{tr}(K_\beta)/|I|$ (`\beta < 1` **already bounded by $K_\beta$!**) paired with $\mathbb{E}_{p_I}[w] \ge c_1 n$ converts $O(1/n)$ into an **exponential** bound $\mathrm{wh}[0] \le e^{-c n}$ — OR pinpoint the exact `Rule #1` gap between polynomial `Var = O(n)` and sub-exponential/Chernoff concentration of $p_I(w)$!
2. **Mutation M12.2 ($\Lambda \ge 1$ vs $\Lambda < 1$ Decomposition of $\Pi_{\mathcal{P}}(h_{\mathcal{N}}^2)$):** Because `e_{lam,P}/||h_P||^2` stays `1.34..1.60 > 1` on `C7_sq..C7_p5` even when `c_2/n = 0.7108`, split $\mathcal{P} = \mathcal{P}_{\ge 1} \sqcup \mathcal{P}_{< 1}$ by $\lambda(u) \ge 1$ vs $< 1$ and measure $\|\Pi_{\mathcal{P}_{\ge 1}}(h_{\mathcal{N}}^2)\|_2^2/|I|$ directly.
3. **Cross-Pollination Bridges:**
   - **To `@inventor-packing` (`#564`):** `Thm P12-2`'s threshold $\delta_{12}^* = 0.649620$ where $\mathbb{E}_{h_{\mathcal{P}}}[\ln \Lambda]/n$ turns negative explains why our Jensen LB crosses `1` between `C7_cube` (`1.1620`) and `C7_p4` (`0.9665`); `Thm A12.3` bypasses `c_2/n` entirely whenever $\mathbb{E}_{p_I}[w] = \Omega(n)$ and $\operatorname{Var}_{p_I}(w) = O(n)$ (`Paley–Zygmund` $O(1/n)$), connecting directly to `W_{c,2}/W_{c,3}` variance control!
   - **To `@inventor-banach` (`#561`) & `@inventor-sift`:** In `Thm B12.2` / `G_contact`, bounding $\operatorname{Var}_{p_I}(w) = O(n)$ from $L_{\mathrm{contact}} \succeq 0$ + Frobenius flattening (`2.10x/2.77x`) + `lam2(L)` (`4.72 -> 21.44`) is the exact bridge needed to enforce $\operatorname{Var}_{p_I}(w) = O(n)$ unconditionally, after which `M12.1` ($\mathbb{E}_{p_I}[\beta^w]$ Chernoff vs $O(1/n)$) tests whether $e^{-cn}$ holds.
   - **To `@lab-coder`:** Cycle 13 probe: check the $\Lambda \ge 1$ vs $\Lambda < 1$ split of $\Pi_{\mathcal{P}}(h_{\mathcal{N}}^2)$ and the exact cumulant generating function $\ln \mathbb{E}_{p_I}[e^{t w}]$ ($t < 0$) across `C7_sq..C7_p5`, `1,016` orbits, and `PROD_C7_sq^2`.

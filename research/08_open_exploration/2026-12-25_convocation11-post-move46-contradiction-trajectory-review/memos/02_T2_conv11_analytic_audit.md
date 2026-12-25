# Convocation 11 — Chair T2 Memo (Analytic Fourier Theorist): Brutal Audit of Branch A, Finite-`k` Pinch Scaling, and Two Non-Circular All-`n` Mechanisms

- **Date:** 2026-12-25
- **Role:** Chair T2 — Analytic Fourier Theorist (`Casey-allard/shannon`)
- **Anchor:** `origin/main` `43c46a775` (post-Move 46)
- **Corridor (unchanged, both branches open):** `3.258840066218353` (Lean 4) $\le$ `3.2588407547461085` (`d=700` `C23`) $\le \Theta(C_7) \le \vartheta(C_7) = 3.3176672073940954$ (`log-gap = 0.0178903522`).
- **Prior-art queries executed:** `atlas_query.py --open-seams`, direct inspection of `OBSTRUCTION_MATRIX.json` buckets `B12, B16, B20–B22, B25–B27, B38–B39, B41–B45, B48–B49, B51`, and `archive_search.py` across `Phi_Sh`, `Rader-7 AltProj`, `hypercontractivity`, `Fekete Legendre`, `Brascamp-Lieb`, `entropic uncertainty`, `log-Sobolev`, `quantum relative entropy`, `small-set expansion`, `Talagrand`, `Tsallis`, `Fisher information`, `Cohn-Elkies`, `Hausdorff-Young`, `Donoho-Stark`, `Poisson summation`, `Wiener algebra`, `Beurling-Selberg`, `Bonami`, `Bloom-Sisask`, `Fourier entropy-influence`, `Keller`, `Prékopa-Leindler`, `Brunn-Minkowski`, `Hirschman`, `W6-SP`, `entropy-slope`, `m_n(s)`, `exp206 Fourier`, `operator-valued Fourier`, `Renyi 3/2`, `Phi_R`, `R_alpha`, `Tsallis stability`.
- **Direct source verification:** Inspected `m41b_part23_out.json`, `m43a_branch_a_dual_cert_wick.py`, `m44a_phi_shannon_and_flat_rader_wick.py`, `m44a_phi_shannon_and_flat_rader_out.json`, `m45a_legendre_free_energy_out.json`, `m45b_fiber_milp_d4_d5_wick.py`, `m46a_legendre_fekete_d6_wick.py`, `m46a_legendre_fekete_d6_out.json`, `2026-12-18_c1-sp-stress-test/README.md`, `2026-12-18_u1-renyi2-stability/README.md`, `scripts/calibration_suite.py`, and `W1_STAT.md#L70-L120`.
- **Compute hygiene:** All verification checks below ran strictly zero-matmul (`CUDA_VISIBLE_DEVICES=""`, `PYTHONDONTWRITEBYTECODE=1 python3 -B`, single-threaded scalar math only).

---

## Executive Verdict (One Screen)

1. **Branch A is currently *reformulating* $\Theta(C_7) < \vartheta(C_7)$, not yet isolating a tractable obstruction — and two concrete mathematical catches need immediate repair:**
   - **2-line exact decomposition:** $\delta(p) := \frac{H_1(p)+\ln E(p)}{n} = \frac{H_1(p)-H_2(p)}{n} + \frac{1}{n}\ln\!\big(1 + \frac{\sum_{x\ne y} W_{xy} p_x p_y}{\|p\|_2^2}\big) \ge 0$, with **$\delta(p) = 0 \iff p = u_I$** for an independent set $I$. Therefore $\Phi_{\mathrm{Sh}}^{(n)}(\eta) = 0 \iff \alpha(C_7^n) \ge \vartheta_7^n e^{-\eta n}$, and $\psi_n(\beta) = \min_{p\in\Delta}\{\delta(p) + \beta\,\eta_{\mathrm{act}}(p)\}$ is its exact Legendre–Fenchel transform.
   - **Catch 1 (`S1` overstatement in `OBSTRUCTION_MATRIX.json`):** Proving $H_1(p) - n\ln\vartheta_7 \ge cn$ on the exact $u_1$-face $P_n$ ($\eta = 0$) does **NOT** unconditionally imply $\Theta(C_7) < \vartheta(C_7)$ without uniform-in-$n$ equicontinuity at $\eta = 0^+$ (the two limits $\lim_{\beta\to\infty}\lim_n \psi_n(\beta)$ vs $\lim_n\lim_{\beta\to\infty}\psi_n(\beta)$ do not commute automatically — a fact already noted in `2026-12-18_c1-sp-stress-test/README.md` but lost in `S1`'s summary line).
   - **Catch 2 (`M44-A` mirror-descent miss):** `M44-A` reported $\Phi_{\mathrm{Sh}}^{(4)}(0.01) = 0.16169$ and $\Phi_{\mathrm{Sh}}^{(5)}(0.01) = 0.16661$, missing the product laws $u_{H_3}\otimes p_1(0.04)$ ($\eta=0.01$, $\delta = \mathbf{0.10666}$) and $u_{H_3}\otimes p_2(0.02)$ ($\eta=0.008\le 0.01$, $\delta = \mathbf{0.09325}$) by **34%–44%**.
2. **`Rader-7 ||p||_2^2 <= 7^{-2n/3}` sign audit resolved:** There is **no** bug in `M41-B` — because `AltProj` projects onto $P_n = \{p \in \Delta : \hat{p}|_{B_0\setminus\{0\}} = 0\}$ ($\eta = 0$ exact), NOT onto independent sets! Since $\vartheta_7^{-n} = 3.3177^{-n} > 3.6593^{-n} = 7^{-2n/3}$, ANY independent set $I$ with $|I| \le \vartheta_7^n$ violates $\|u_I\|_2^2 \le 7^{-2n/3}$. Thus $\|p\|_2^2 \le 7^{-2n/3}$ is **strictly an $\eta = 0$ face statement** (saturated by $H_3^{\otimes k}$ at $n=3k$, $\|u_{H_3}\|_2^2 = 1/49 = 7^{-2}$), and **cannot** be lifted continuously to $\eta > 0$ in Rényi-2 because `M44-A` killed $\Phi_{R_2}(\eta)$ for every $\eta > 0$.
3. **Finite-`k` `H_9^4 / H_9^5 / H_12^3` push is saturating and wrong-direction:** The certified first differences of `k*(vt(H_9)-rt_k)` are `+0.004755` ($k=1\to 2$), `+0.004531` ($k=2\to 3$), and **`+0.001261`** ($k=3\to 4$, certified `M45-C`; `+0.001960` raw all-$F_1$ `M46-C`). Combined with `M_k(1/k) >= J` proving `rt_k = vt_H - c/k + O(1/k^2) -> vt_H` on both `H_9` and `H_12`, further polishing of `H_9^4/H_9^5/H_12^3` is a **finite-$k$ polish trap** unless a super-constant growth $\Omega(k)$ appears — and even then, $H_9 \le H_{12} \le C_7$ points the **wrong way** for upper-bounding $C_7$.
4. **Two genuinely new, non-duplicate analytic mechanisms (checked against all 51 buckets):**
   - **`T2-1` (Spike-Immune Fractional Rényi-$\alpha$ Stability $\Phi_{R_\alpha}(\eta)$, $\alpha \in (1,2)$):** Breaks `M44-A`'s $\Phi_{R_2}$ spike kill via the exact proved threshold $\eta_{\mathrm{spike}}(\alpha) = \big(\frac{2}{\alpha} - 1\big)\eta^*$ (positive for all $\alpha < 2$!), keeping pure $\ell_\alpha$-norm structure amenable to $(p,q)$ Hausdorff–Young / Riesz–Thorin interpolation.
   - **`T2-2` (Fourier-Domain `B49` 3-Color Tracial `B_0`-vs-Complement Audit — `S1 × B49`):** Tests whether `exp206/exp211`'s exact-$\mathbb{Q}$ synchronous tracial dual (`alpha_qc(C_7^2)=10, <=35`, all $t$-coeffs $= 0$) puts its PSD mass on $B_0$ or off-$B_0$ (`Z_7^n \ B_0`), plus the missing `G_27` calibration gate — directly deciding whether `B49` escapes `B20–B22/B38–B39` via a high-frequency non-abelian mechanism or collapses onto `B_0`.

---

## 1. Line-by-Line Audit of Branch A Kills & Survivors (`M41-B` through `M46-A`)

### 1.1 `M44-A`: `Phi_R2(eta)`, `Phi_flat(eta>0)`, and `Phi_Sh(eta)`

Let $W_{u_1} = I + u_1 A(C_7)$ with $u_1 = (2\cos(\pi/7))^{-1} \approx 0.554958132$, $\vartheta_7 = 7/(1+2u_1) \approx 3.3176672074$, $\ln\vartheta_7 \approx 1.1992618876$, and $E(p) := \langle p, W_{u_1}^{\otimes n} p \rangle \ge \vartheta_7^{-n}$ on $\Delta(\mathbb{Z}_7^n)$. Define:
$$\eta_{\mathrm{act}}(p) := \frac{1}{n}\ln(\vartheta_7^n E(p)) \ge 0, \qquad \delta(p) := \frac{H_1(p) + \ln E(p)}{n}.$$

**Exact 2-Line Decomposition (Proved):** Because $W_{u_1}^{\otimes n}$ is entrywise nonnegative with unit diagonal, $E(p) = \|p\|_2^2 + \sum_{x \neq y} (W_{u_1}^{\otimes n})_{xy} p_x p_y \ge \|p\|_2^2 = e^{-H_2(p)}$. Therefore:
$$\delta(p) = \underbrace{\frac{H_1(p) - H_2(p)}{n}}_{\ge 0,\;=\,0\iff p\text{ flat on }\operatorname{supp}(p)} + \underbrace{\frac{1}{n}\ln\!\left(1 + \frac{\sum_{x\ne y}(W_{u_1}^{\otimes n})_{xy} p_x p_y}{\|p\|_2^2}\right)}_{\ge 0,\;=\,0\iff \operatorname{supp}(p)\text{ is an IS}} \ge 0,$$
with **equality $\delta(p) = 0 \iff p = u_I$ is uniform on an independent set $I$**, in which case $\eta_{\mathrm{act}}(u_I) = \ln(\vartheta_7 / |I|^{1/n})$.

**What this proves brutally honestly about $\Phi_{\mathrm{Sh}}^{(n)}(\eta) := \min_{p\in\Delta}\{\delta(p) : \eta_{\mathrm{act}}(p) \le \eta\}$:**
- **Zero set:** $\Phi_{\mathrm{Sh}}^{(n)}(\eta) = 0 \iff \alpha(C_7^{\boxtimes n}) \ge \vartheta_7^n e^{-\eta n}$. So the *threshold* where $\Phi_{\mathrm{Sh}}^{(n)}$ hits $0$ is literally `code_eta(n) = ln(vt_7 / alpha_n^{1/n})` (`M44-A`: `C_7^3: 0.03376`, `C_7^4: 0.02873`, `C_7^5: 0.01819`).
- **Equivalence to $\Theta < \vartheta$:** $\Theta(C_7) < \vartheta(C_7) \iff \exists\,\eta_0 > 0$ with $\liminf_{n\to\infty}\Phi_{\mathrm{Sh}}^{(n)}(\eta_0) > 0$ — i.e., **not** just restating $\Theta < \vartheta$ on the *value* of $\Phi_{\mathrm{Sh}}$, because $\Phi_{\mathrm{Sh}}^{(n)}(\eta) > 0$ also rules out *soft/approximate* non-IS probability distributions with tiny energy excess $\eta$ and near-minimal entropy! **However**, it isolates no *bound* on $\delta(p)$ by itself: without a separate inequality bounding $H_1(p)-H_2(p)$ against the edge-energy penalty $\sum_{x\ne y} W_{xy} p_x p_y / \|p\|_2^2$ uniformly in $n$, $\Phi_{\mathrm{Sh}}$ is a sharper **target functional**, not a proof mechanism.
- **Mirror-descent suboptimality in `M44-A` (verified):** By exact Fekete subadditivity of $\Phi_{\mathrm{Sh}}$ on products:
  - At $n=4, \eta=0.01$: $u_{H_3}\otimes p_1(\eta_1=0.04)$ has $\eta_{\mathrm{act}} = \frac{3(0)+0.04}{4} = 0.01000$ and $\delta = \frac{3(0.09801155)+0.132619}{4} = \mathbf{0.106663}$ vs `M44-A`'s reported **`0.161691`** (`+51.6%` high!).
  - At $n=5, \eta=0.01$: $u_{H_3}\otimes p_2(\eta_2=0.02)$ has $\eta_{\mathrm{act}} = 0.00800 \le 0.01$ and $\delta = \frac{3(0.09801155)+2(0.086103)}{5} = \mathbf{0.093248}$ vs `M44-A`'s reported **`0.166606`** (`+78.7%` high!).
  - **Consequence:** Do **not** cite `M44-A`'s `C_7^4`/`C_7^5` `Phi_Sh` values as true global minima; `M46-A` fixed the seeding gap in Legendre space, not in constrained `Phi_Sh` space.
- **`Phi_R2(eta)` and `Phi_flat(eta>0)` kills (`M44-A`):** Both kills are **exact and airtight**. For `Phi_R2`, $q = (1-a)\mathrm{Unif} + a\delta_0$ with $a^2 = (e^{\eta n}-1)/(\vartheta_7^n-1)$ drives $H_2(q)/n \to \ln\vartheta_7 - \eta$ for all $n > \ln(2)/\eta$ (while $H_1(q)/n \to \ln 7$). For `Phi_flat`, packing vertices at the cap $U = e^{\eta n}\vartheta_7^{-n}$ drives `gap -> -eta`. Neither can be resurrected.

### 1.2 `M45-A` & `M46-A`: Legendre Free-Energy Dual $\psi_n(\beta)$

$$\psi_n(\beta) := \frac{1}{n}\min_{p\in\Delta(\mathbb{Z}_7^n)}\{H_1(p) + (1+\beta)\ln E(p)\} + \beta\ln\vartheta_7 = \min_{p\in\Delta}\big\{\delta(p) + \beta\,\eta_{\mathrm{act}}(p)\big\} = \inf_{\eta\ge 0}\big\{\Phi_{\mathrm{Sh}}^{(n)}(\eta) + \beta\eta\big\}.$$

**What `M45-A` / `M46-A` mathematically prove — and what they do NOT:**
1. **Why $u_{I_n}$ MUST win at small $\beta$ (`beta <= 1.0` on `n=1,3,4,5,6`):** Because $\delta(p) = 0 \iff p = u_I$ and $u_{I_n}$ minimizes $\eta_{\mathrm{act}}$ over all independent sets, for *every* finite $n$ there is a strictly positive critical slope
   $$\beta_c(n) = \inf_{p \notin \{u_I\},\; \eta_{\mathrm{act}}(p) < \eta_{\mathrm{code}}(n)} \frac{\delta(p)}{\eta_{\mathrm{code}}(n) - \eta_{\mathrm{act}}(p)} > 0$$
   below which $u_{I_n}$ attains $\psi_n(\beta) = \beta\,\eta_{\mathrm{code}}(n)$ **identically**. Observing `u_{I_n}` win at $\beta \le 1.0$ says nothing negative about $\Theta < \vartheta$ and does **not** prove $\beta_c(\infty) \ge 1$!
2. **Exact asymptotic limits & trivial envelope (`C23` + `H_3`):**
   By Fekete subadditivity, $\psi(\beta) := \lim_{n\to\infty}\psi_n(\beta)$ exists, is concave, nondecreasing, $\psi(0) = 0$, and satisfies:
   - **$\beta \to 0^+$:** $\lim_{\beta\to 0^+} \psi(\beta)/\beta = \ln(\vartheta_7 / \Theta(C_7))$ — an **exact tautological reformulation** of $\Theta(C_7)$.
   - **$\beta \to \infty$ (order-of-limits trap!):**
     $$\lim_{\beta\to\infty} \lim_{n\to\infty} \psi_n(\beta) = \lim_{\eta\to 0^+} \liminf_{n\to\infty} \Phi_{\mathrm{Sh}}^{(n)}(\eta) \;\le\; \lim_{n\to\infty} \lim_{\beta\to\infty} \psi_n(\beta) = \lim_{n\to\infty} \Phi_{\mathrm{Sh}}^{(n)}(0) \;\le\; \delta(H_3) = 0.09801155.$$
     **Critical consequence:** $\Theta(C_7) < \vartheta(C_7) \iff \exists\,\beta > 0$ with $\psi(\beta) > 0$ (left-hand limit), **NOT** $\lim_{n\to\infty}\Phi_{\mathrm{Sh}}^{(n)}(0) > 0$ (right-hand limit). Thus `S1`'s summary line in `docs/OBSTRUCTION_MATRIX.json` (*"true $H(p)-n\ln\vartheta(C_7)\ge cn$ unconditionally implies $\Theta(C_7)<\vartheta(C_7)$"*) is **incomplete** without uniform-in-$n$ continuity at $\eta = 0^+$.
   - **Unconditional upper envelope from `C23` + `H_3`:** Since $\eta_{C23} = \ln(\vartheta_7 / 3.2588407547) = 0.01789035$ and $\delta(H_3) = (\ln 49 - 3\ln\vartheta_7)/3 = 0.09801155$:
     $$\psi(\beta) \le \min\!\big(0.01789035\,\beta,\; 0.09801155\big), \qquad \text{crossover } \beta^* = \frac{\delta(H_3)}{\eta_{C23}} = \mathbf{5.4785}.$$
     That **completely explains** `M46-A`'s exact phase locks (`C_7^3 -> H_3` at $\beta=5$, `C_7^6 -> H_3\times H_3` at $\beta=8$): at $\beta = 8$, `H_3^k` already beats `C23` (`gamma <= 0.01225 < 0.01789`, giving only $\Theta \le 3.2773$ at $\beta=8$ and $\to \vartheta_7$ as $\beta\to\infty$).
3. **Verdict on `M46-A`:** Exact Fekete consistency (`9/9` pairs, `1.33e-14`) is great numerical hygiene (and reveals `I_1120` is worse in rate than `I_367`, explaining why `C_7^6` at $\beta=3..5$ tracks `prod_1x5`!), but **$\psi_n(\beta)$ provides no all-$n$ bounding mechanism yet**. Notice also `C_7^4, C_7^5, C_7^6` at $\beta=2..5$ all have $\gamma_n(\beta) = \psi_n(\beta)/\beta$ converging downward toward the `C23` ceiling (`0.01789`) or below only where finite-$n$ `code_eta` is already small (`n=5, beta=2: 0.01696`, `n=5, beta=3: 0.01550`).

### 1.3 `M41-B` `Rader-7 ||p||_2^2 <= 7^{-2n/3}` Sign Check, `H_3 t*=1.0`, and `T2-Ribet-1 A3`

**Sign check (verified):**
| $n$ | $\vartheta_7^{-n}$ | $7^{-2n/3}$ | Ratio $7^{-2n/3}/\vartheta_7^{-n}$ | `M41-B` `AltProj` `max \|\|p\|\|_2^2` on $P_n$ | Ratio vs $7^{-2n/3}$ |
|---:|---:|---:|---:|---:|---:|
| 1 | `0.301417` | `0.273276` | `0.9066` | `0.230851` (`p1`) | `0.8448` |
| 2 | `0.090852` | `0.074680` | `0.8220` | `0.063173` (`u1-renyi2`) | `0.8459` |
| 3 | `0.027384` | `0.020408` | `0.7453` | `0.020408` (`H_3`, exact!) | **`1.0000`** |
| 4 | `0.008254` | `0.005577` | `0.6757` | `0.003530` (`full`) / `0.003737` (`stat`) | `0.6330 / 0.6701` |
| 5 | `0.002488` | `0.001524` | `0.6126` | `0.000660` (`full`) / `0.000793` (`stat`) | `0.4328 / 0.5205` |
| 6 | `0.000750` | `0.000416` | `0.5554` | $H_3\times H_3$: `0.000416` | `1.0000` (LB) |

- **Why there is NO contradiction with `3.3177^{-n} > 3.6593^{-n}`:** `M41-B` projects onto **$P_n = \Delta(\mathbb{Z}_7^n) \cap \{\hat{p}|_{B_0\setminus\{0\}} = 0\}$ ($\eta = 0$ exact!)**. An independent set $I$ of size $\vartheta_7^n$ would lie in $P_n$ and have $\|u_I\|_2^2 = \vartheta_7^{-n} > 7^{-2n/3}$, so **proving $\|p\|_2^2 \le 7^{-2n/3}$ on $P_n$ would rule out exact $\alpha(C_7^n) = \vartheta_7^n$** (and in fact any $\alpha(C_7^n) > 7^{2n/3}$, which we already know fails to happen only because `H_3` isn't an IS — note `H_3` achieves `1/49 = 7^{-2}` exact, beating `2026-12-18 u1-renyi2-stability`'s sampled `R_3 = 0.015744`!).
- **Fatal continuity gap:** Even if $\max_{p\in P_n}\|p\|_2^2 \le 7^{-2n/3}$ holds for ALL $n$, it does **NOT** imply $\Theta(C_7) < \vartheta(C_7)$! An asymptotic sequence of independent sets with $|I_n| = \vartheta_7^n e^{-\eta_n n}$ ($\eta_n \to 0^+$, e.g. $\eta_n = \frac{\ln n}{n}$) has $\Lambda_n(u_{I_n}) = e^{\eta_n n} - 1 \to \infty$ and does **not** lie in $P_n$; moreover, `M44-A` proved that $\max \|p\|_2^2$ is **discontinuous at $\eta = 0^+$** as $n \to \infty$ under $\Lambda_n(p) \le e^{\eta n} - 1$.
- **`H_3 t^* = 1.0` (`M43-A`):** Certifies only that $\max_{p\in P_3} p(H_3) = 1.0$ (i.e., $u_{H_3}$ sits on a supporting hyperplane of $P_3$ — note `M43-A`'s docstring itself caught the convexity issue: $\|p\|_2^2$ is convex, so a KKT hyperplane at $p^*$ does not upper-bound $\|p\|_2^2$ globally without extreme-point enumeration). Purely a finite-$n=3$ geometric fact about the subgroup $H_3$.
- **`T2-Ribet-1 A3` (`M43-A`):** Note `m41b_part23_out.json` had an unscaled $K_1$ bug (`C_5 res/bnd = 5.45e7`), fixed in `verify_move41.py` and `M43-A` (`C_5 <= 8.33e-17`, `I_10..I_1120 res/bnd in [0.063259, 0.145813]`). **Why it cannot force a contradiction:** `res/bnd <= 1.0` is an **unconditional upper bound** satisfied by every independent set on every graph — including along a sequence with $\delta_n \to 0$ if $\Theta = \vartheta$! It only becomes a lever if paired with a *lower* bound on `res` that outgrows $\sqrt{\mathrm{coeff}\cdot \alpha_i \cdot \delta_n}$.

### 1.4 `M44-B` & `M45-B`: Integer Fiber Multiplicity `S(x)` (Analytical Check)

- **Exact closed form for the LP ceiling (`M45-B`, 7/7 exact match):** Every fractional LP in `M45-B` equals $(q/2)^{d-k}\alpha(C_q^k)$: `C_5^4 S_1, S_2 = 31.2500`; `C_7^2 S_1 = 10.5000`; `C_7^3 S_1 = 36.7500`; `C_7^4 S_1 = 128.6250`; `C_7^4 S_2 = 122.5000`; `C_7^5 S_2 = 428.7500`.
- **Even integer MILP collapses past `d=3`:** `C_5^4 S_1/S_2 = 30` (`1.200x vt^4`), `C_7^4 S_1/S_2 = 122` (`1.007x vt^4`), `C_7^5 S_2 = 427` (`1.062x vt^5`).
- **Any non-MILP (analytic second-moment / additive-energy / Fourier-restriction) life left in `S(x)`?** **No.**
  - By Parseval, $\sum_x S_k(x)^2 = q^{-(d-k)}\sum_{\eta\in\mathbb{Z}_q^{d-k}}|\hat{1}_I(0,\eta)|^2$ — it reads only the **zero-frequency-in-$a$** subspace, which is invariant under shifting each fiber independently.
  - On `C_5^4 KF_chiral` and `C_5^6 I_3(f)`, $S_1(x) \in \{0, 1\}$ identically (so $S_1^2 = S_1$ and variance is purely Bernoulli).
  - On `C_7`, `M44-B` shows `maxS = 2` on `I_10, I_33, I_108, I_367, I_1120, I_3686, I_12143` (only suboptimal `I_1109` hits `3`), with `wf(2)` oscillating non-monotonically (`0.024 -> 0.123 -> 0.022 -> 0.247`).
  - **Verdict:** **DEAD** as an asymptotic upper-bound route (subsumed by `B12` additive energy, `B26` 2-point fiber×clique cuts, and `M45-B` MILP).

---

## 2. Explicit Answers to the 3 Brutal Trajectory Audit Questions

### Q1 — Finite-`k` / Wrong-Direction Trap Audit (`H_9^4, H_9^5, H_12^3`)
**Direct answer: Yes, pushing `H_9^4`, `H_9^5`, or `H_12^3` is a seductive finite-`k` polish trap for $\Theta(C_7)$.**
- `H_9 <= H_12 <= C_7` goes the **wrong direction** to upper-bound `C_7`. Even a hypothetical proof of $\Theta(H_9) < \vartheta(H_9)$ does **not** bound $\Theta(C_7)$.
- On both `H_9` (`min H_0[diag ∪ E] = +0.065580 > 0`) and `H_12` (`+0.011479 > 0`), the analytic family `M_k(1/k) >= J` proves `rt_k = vt_H * (vt'_H/vt_H)^{1/k} = vt_H - c/k + O(1/k^2) -> vt_H` with **constant** `k*gap` (`0.005020` on `H_9`, `0.003793` on `H_12`).
- Even with the full `B_4` Schrijver union (`M44-C -> M45-C -> M46-C`), the **first differences of `k*gap` on `H_9^k` are visibly flattening:**
  - $k=1\to 2$: `0.005020 -> 0.009775` ($\Delta = +0.004755$)
  - $k=2\to 3$: `0.009775 -> 0.014306` ($\Delta = +0.004531$)
  - $k=3\to 4$: `0.014306 -> 0.015567` ($\Delta = +0.001261$ certified `M45-C`; `0.016266` raw all-$F_1$ `M46-C`, $\Delta = +0.001960$)
  If `k*gap` saturates around `0.02`, then at `k=10` `rt_10 = 3.3115` and at `k=100` `rt_100 = 3.3133 -> vt(H_9) = 3.313539`!
- **Only legitimate reason to keep `H_9/H_12` in the portfolio:** as a *cheap negative-control* test for whether Schrijver $\vartheta'$ itself produces a super-constant `k*gap` (it currently does not). Stop spending multi-hundred-second `wick` runs polishing `H_9^4/H_9^5/H_12^3` unless tied to a global mechanism escaping `B16+B38+B39` (`S3`).

### Q2 — Branch A Circularity & Non-Circular All-`n` Path Audit
**Direct answer: Branch A as currently framed is *semi-circular* and missing a continuity bridge — and `S4` (`Q_H / Q_H^+`) deserves equal or higher priority until Branch A exhibits a genuine all-`n` inequality.**
- Honest scorecard of every Branch A piece:
  - `Phi_R2(eta)` (`M44-A`): **KILLED** ($\eta > 0$, exact spike).
  - `Phi_flat(eta>0)` (`M44-A`): **KILLED** (cap packing gives `gap -> -eta`).
  - `RLT-3 + edge_zero A2` (`M41-B`): **KILLED** (`delta/x0` decays `13x–47x/dim`).
  - `S_1/S_2` fiber MILP (`M45-B`): **KILLED** past `d=3`.
  - `Rader-7 ||p||_2^2 <= 7^{-2n/3}` (`M41-B`): **$\eta=0$-only**; discontinuous at $\eta=0^+$ in Rényi-2.
  - `H_3 t*=1.0` (`M43-A`): **Finite $n=3$ geometric fact**, not an all-$n$ inequality.
  - `T2-Ribet-1 A3` (`M43-A`): **Unconditionally satisfied** (`<= 1.0`) even if $\Theta = \vartheta$.
  - `Phi_Sh(eta)` (`M44-A`) & `psi_n(beta)` (`M45-A/M46-A`): **Non-circular target functionals** ($\psi(\beta) > 0$ at any fixed $\beta > 0$ unconditionally proves $\Theta < \vartheta$!), **but** with NO all-$n$ lower-bound theorem yet, and `M46-A` already bounded above by $\min(0.01789\,\beta, 0.09801)$.
- **What the evidence says about `Theta(C_7) < vt(C_7)` vs `Theta(C_7) = vt(C_7)`:**
  - *Honest epistemic status:* Zero all-$n$ evidence rules out $\Theta(C_7) = \vartheta(C_7)$ (`S4`). Both branches remain genuinely open. Elevating `Q_H / Q_H^+` (`S4`, one-way equality test) and **Fourier-auditing `B49`** (`T2-2` below, the *only* surviving family in the repo that actually drops `alpha_qc(C_7^2)=10, alpha_qc(C_7^3)<=35` below $\vartheta^d$!) to **at least equal priority** with Branch A is strictly justified by the post-Move-46 data.

### Q3 — Highest-Leverage Genuinely New Mechanisms & Moves 47–49 Plan
See Section 3 below for two non-duplicate, falsifiable, zero-matmul mechanisms (`T2-1` and `T2-2`) with exact bucket/assumption tags, 5-graph calibration, and concrete Moves 47–49 falsification tests.

---

## 3. Two Genuinely New, Non-Circular All-`n` Analytic Mechanisms

### Mechanism `T2-1` — Spike-Immune Fractional Rényi-$\alpha$ Stability $\Phi_{R_\alpha}(\eta)$ ($\alpha \in (1, 2)$)

- **Closed buckets & broken assumptions:**
  - Breaks **`M44-A`'s `Phi_R2(eta)` kill** (which assumed $\alpha = 2$, where the spike threshold vanishes identically).
  - Breaks **`B20`/`B21`** (which used $\ell_\infty$ `max x_0` or dropped physical-space positivity $x \ge 0$).
  - Prior-art check: `archive_search.py` returned **`0` hits** for `R_alpha`, and `Tsallis stability` / `Stage 14` killed *corner constraints* $\sum a_v^q \le f(G)$ — NOT $\ell_\alpha$-norm stability under the $u_1$-face energy constraint $E(p) \le e^{\eta n}\vartheta_7^{-n}$!
- **Exact definition & proved spike-immunity theorem:**
  For $\alpha \in (1, 2)$, define $H_\alpha(p) := \frac{1}{1-\alpha}\ln\|p\|_\alpha^\alpha$, $\delta_{R_\alpha}(p) := \frac{H_\alpha(p)+\ln E(p)}{n}$, and
  $$\Phi_{R_\alpha}^{(n)}(\eta) := \min_{p\in\Delta(\mathbb{Z}_7^n)}\big\{\delta_{R_\alpha}(p) : \eta_{\mathrm{act}}(p) \le \eta\big\}, \qquad \psi_{n,\alpha}(\beta) := \min_{p\in\Delta}\big\{\delta_{R_\alpha}(p) + \beta\,\eta_{\mathrm{act}}(p)\big\}.$$
  **Theorem (Multi-Spike Threshold — Proved):** For any $I_n$ with $\eta_n = \ln(\vartheta_7/|I_n|^{1/n}) > 0$ (including $\delta_0$ with $\eta_n = \ln\vartheta_7$), the `M44-A` mixture $q = (1-a)\mathrm{Unif} + a u_{I_n}$ with $\Lambda_n(q) = e^{\eta n}-1$ ($a^2 = (e^{\eta n}-1)/(e^{\eta_n n}-1)$) satisfies:
  $$\lim_{n\to\infty} \frac{H_\alpha(q)}{n} = \min\!\left(\ln 7,\; \ln\vartheta_7 - \eta_n + \frac{\alpha}{2(\alpha-1)}(\eta_n - \eta)\right) \ge \ln\vartheta_7 \quad \Longleftrightarrow \quad \eta \le \left(\frac{2}{\alpha} - 1\right)\eta_n.$$
  **Verified numerically at $n = 500$ (`eta_C23 = 0.01789035`):**
  | $\alpha$ | $\eta_{\mathrm{spike}}(\alpha)$ vs $I_{500}$ | $\eta_{\mathrm{spike}}$ vs $\delta_0$ | $H_\alpha/n - \ln\vartheta_7$ (`eta=0.002`) | `eta=0.005` | `eta=0.010` |
  |---:|---:|---:|---:|---:|---:|
  | `1.25` | **`0.01073`** | `0.71956` | `+0.02184` | `+0.01434` | **`+0.00184`** |
  | `1.50` | **`0.00596`** | `0.39975` | `+0.00595` | **`+0.00145`** | `-0.00605` |
  | `1.75` | **`0.00256`** | `0.17132` | `+0.00065` | `-0.00285` | `-0.00868` |
  | `2.00` | `0.00000` | `0.00000` | `-0.00200` | `-0.00500` | `-0.01000` |
  The same proof holds for $q = (1-a)u_{H_3^{\otimes k}} + a\delta_0$ (at $\alpha=1.5$, $\delta_0$ cannot beat $H_3$'s `1.2973` until $\eta > 0.33441$).
- **Why this has a sharper analytic bridge than $\Phi_{\mathrm{Sh}}$:**
  1. $\Phi_{\mathrm{Sh}}(\eta) \ge \Phi_{R_\alpha}(\eta) \ge \Phi_{R_2}(\eta)$ and $\delta_{R_\alpha}(p) = 0 \iff p = u_I$ for all $\alpha \in (1, 2]$.
  2. Unlike $H_1$ (transcendental $\sum p\ln p$), $\|p\|_\alpha^\alpha$ is a **pure Banach-space norm** bridging $\ell_1 \to \ell_\infty$ and $\ell_2 \to \ell_2$ via Riesz–Thorin / Hausdorff–Young interpolation on $B_0$ — offering the first spike-immune setting where fractional norm interpolation can act directly without triggering `M44-A`'s $\delta_0$ collapse.
  3. *Honest disclaimer:* This is a **non-circular target + interpolation arena**, NOT yet a proved all-$n$ lower bound on $\Phi_{R_\alpha}$.
- **5-Graph Calibration:**
  1. `C_5`: $u_{I_5}$ flat $\implies \delta_{R_\alpha} = 0, \eta = 0$. **PASS.**
  2. `C_5^4 KF_chiral`: flat ($25$v) $\implies \delta_{R_\alpha} = 0, \eta = 0$. **PASS.**
  3. `C_5^6 I_3(f)`: flat ($125$v) $\implies \delta_{R_\alpha} = 0, \eta = 0$. **PASS.**
  4. `W32.3` ($\Delta_{C_5}(G)$): well-defined on any Cayley/abelian graph; `H_3` flat $\implies \delta_{R_\alpha}(H_3) = 0.09801$ for all $\alpha$. **PASS.**
  5. `G_27` (`SRG(27,10,1,5)`, $\alpha=6, \Theta=7, \vartheta=9$): $\eta^* = \ln(9/7) = 0.2513 \implies \eta_{\mathrm{spike}}(1.5) = \mathbf{0.0838} > 0$ — **a genuine positive control** where $\Phi_{R_{1.5}}(0.05)$ must stay strictly positive!

### Mechanism `T2-2` — Fourier-Domain `B49` 3-Color Tracial `B_0`-vs-Complement Audit (`S1 × B49` Cross-Angle Hook)

- **Closed buckets & broken assumptions:**
  - Breaks **`B20–B22, B25–B26, B45`** (classical 2-point / scalar $u_1$-face relaxations) and **`B38+B39`** (any cone $CP \subseteq K \subseteq S_+$, $S_+ \subseteq K$, or finite positive-map cone) by replacing scalar $p \in \Delta(\mathbb{Z}_7^n)$ with **synchronous $\chi$-color tracial PVM moments** $\tau(E_x E_y)$ (`B49`, `exp206/exp211`).
  - Prior-art distinction: Convocation 6's `T1-2` analyzed `(Z_a, Y_1)` empirically without decomposing `exp206/exp211` onto the $\mathbb{Z}_7^n$ Fourier partition $B_0$ vs $\mathbb{Z}_7^n \setminus B_0$; Move 32 deprioritized `S2` on the *scalar* `t`-coeff ratio $r_{3\to 4} \le 0.00195$ (`0/406` active $t$-coeffs), **not** on the operator-valued Fourier support $\widehat{E}(\xi) = \sum_x \omega^{-\langle\xi,x\rangle} E_x$.
- **Exact hypothesis (falsifiable in 1 run):**
  Decompose the exact-$\mathbb{Q}$ `exp206` ($C_7^2$, $\alpha_{qc}=10$) and `exp211` ($C_7^3$, $\alpha_{qc}\le 35$) dual matrix blocks `(Z_a, Y_1)` in the Rader-7 Fourier basis of $\mathbb{Z}_7^n$ into $B_0 = \{0, \pm 1, \pm 2\}^n$ vs $\mathbb{Z}_7^n \setminus B_0$ (modes with at least one $\pm 3$ coordinate, where $\hat{W}_{u_1} = 0$).
  - **Outcome A (`B_0`-dominated):** Restricting `B49`'s dual strictly to translation-invariant $B_0$-only Fourier modes still certifies $\alpha_{qc}(C_7^2) = 10$ and $\alpha_{qc}(C_7^3) \le 35$ — opening a **direct Kronecker/tensor-product lift** of `B49` to all $n$ inside `S1`!
  - **Outcome B (off-$B_0$-dominated):** Restricting to $B_0$ collapses $\alpha_{qc}$ back to $\vartheta_7^n$ — proving cleanly that `B49`'s power comes from **high-frequency ($\pm 3$) non-abelian PVM coupling**, completely separating `B49/S2` from `S1`!
- **5-Graph Calibration:**
  1. `C_5`: $\alpha_{qc}(C_5)=2, \alpha_{qc}(C_5^2)=5$. **PASS.**
  2. `C_5^4 KF_chiral` & `C_5^6 I_3(f)`: classical feasible PVMs exist at `25` and `125` (exact rank-1 commuting projections $E_x = 1_{x\in I} I$). **PASS.**
  3. `W32.3` ($\Delta_{C_5}(G)$): `B49` already certified `Cbar_7^2 = [4.2400638, 4.2400639]` (`root = 2.0591415 < vt(Cbar_7)`) in `M43-B` (`chordal_decomposition_enable=False`). **PASS.**
  4. `G_27` (`SRG(27,10,1,5)`, $\lambda=1 \implies \omega(G_{27})=3$, $\alpha=6, \Theta=7, \vartheta=9$): **Must be tested!** Computing synchronous $\chi(G_{27})$-color `alpha_qc(G_27)` (`27v`, `[EXT-CONIC]`) tests whether `B49` beats `vartheta(G_27) = 9` on Haemers' canonical positive control.

---

## 4. Concrete Moves 47–49 Zero-Matmul Build/Test Plan

All probes strictly zero-matmul (AST `0` violations; Rader-7/5 butterflies + bitshifts/XOR/popcount; any conic call tagged `[EXT-CONIC]` with `chordal_decomposition_enable=False`).

- **Move 47 (Fast Falsification):**
  1. **`M47-A` (`T2-2` Fourier dissection + `G_27` gate, `[EXT-CONIC]`):** Compute exact Rader-7 spectral mass split ($B_0$ vs $\mathbb{Z}_7^n\setminus B_0$) of `exp206` (`C_7^2`) and `exp211` (`C_7^3`) duals; test `$B_0$-only` restricted `B49` on `C_7^2` (`10` vs `11.0069`) and `C_7^3` (`35` vs `36.5173`). Compute synchronous $\chi(G_{27})$-color `alpha_qc(G_27)` (positive control vs `9.0` and `7.0`).
  2. **`M47-B` (`T2-1` spike-immune `psi_{n,alpha}(beta)` calibration, zero-matmul C99/Rader-7):** Run product-seeded `psi_{n,alpha}(beta)` at $\alpha \in \{1.25, 1.50, 1.75\}$ on `C_5^{2,4}`, `C_7^{1..6}` (`117,649v`), and `G_27` (`27v`, positive control vs $\eta_{\mathrm{spike}}(1.5) = 0.0838$). Also audit `M44-A` `Phi_Sh` `C_7^{4,5}` with `H_3`-product seeds to replace the suboptimal `0.16169 / 0.16661` entries.
- **Move 48 (Kill or Scale):**
  - If `M47-A` yields **Outcome A** (`B_0`-only `B49` beats $\vartheta^d$): attempt a pure-`B_0` Kronecker/Wedderburn lift of `B49` to `C_7^4` (and verify `G_27` calibration). If **Outcome B**: record the clean structural separation between `S1` and `B49`, and redirect `S2` to off-$B_0$ ($\pm 3$ mode) non-abelian constraints.
  - If `M47-B` finds $\psi_{n,\alpha}(\beta)$ staying strictly bounded away from `0` and **below** the `M46-A` `H_3` lock at $\beta \in [2, 12]$ on `G_27` and `C_7^{4..6}`: test explicit **$(p,q)$ Hausdorff–Young / Riesz–Thorin** dual inequalities on $\|p\|_\alpha$ restricted to $B_0$.
- **Move 49 (Synthesis / All-`n` Bridge & Hygiene):**
  - Fix `S1`'s wording in `docs/OBSTRUCTION_MATRIX.json` (only when authorized) to flag the $\lim_\beta\lim_n$ vs $\lim_n\lim_\beta$ equicontinuity requirement explicitly.
  - Re-allocate `wick` compute away from further `H_9^4 / H_9^5 / H_12^3` finite-$k$ polishing unless a super-constant `k*gap` jump appears; split remaining budget between `T2-1`/`T2-2` and `S4` (`Q_H / Q_H^+`).

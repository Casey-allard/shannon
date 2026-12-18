# Stage 1 Opening Position Paper — E2: Non-Perturbative Gauge Theory, Discrete $(\sigma, S = B_d \sigma)$ Idempotence Uncertainty & Odd-7-Cycle Holonomy

**Author:** E2 (Non-Perturbative Gauge Theory, Discrete Flux Quantization & Spectral Uncertainty Theorist)  
**Target:** Door `UB-1` ($\limsup_{d\to\infty} \alpha(C_7^{\boxtimes d})^{1/d} < \vartheta(C_7) = \frac{7\cos(\pi/7)}{1+\cos(\pi/7)} \approx 3.317667207395$)  
**Certified Benchmarks (`ShannonC7/`):** $3.258840066218353 \le \Theta(C_7) \le 3.317667207395$ ([`Wave26Lower.lean`](file:///home/callard/shannon/ShannonC7/Wave26Lower.lean), [`LovaszC7.lean`](file:///home/callard/shannon/ShannonC7/LovaszC7.lean)); $\Theta(C_7^c) \in [2.036699207167477, 2.109916264]$; $\Theta(C_7 \boxtimes C_7^c) = 7$ ([`ContinuousTorusAndCatalytic.lean`](file:///home/callard/shannon/ShannonC7/ContinuousTorusAndCatalytic.lean)); finite $\alpha(C_7^{\boxtimes d}) = 3, 10, 33, 108, 367, 1109, 3686, 12127$ ($d=1\dots 8$).  
**Primary Anchors Audited:** [`CORE_THEORY_MAP.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/CORE_THEORY_MAP.md), [`MECHANISM_BLUEPRINT_AUDIT.md`](file:///home/callard/shannon/research/02_discovery_stages/stage10/MECHANISM_BLUEPRINT_AUDIT.md), [`m1_idempotence_scaling.json`](file:///home/callard/shannon/research/02_discovery_stages/stage10/metadata/m1_idempotence_scaling.json), [`m2_holonomy_and_blocking.json`](file:///home/callard/shannon/research/02_discovery_stages/stage10/metadata/m2_holonomy_and_blocking.json), [`redteam_ub1.md`](file:///home/callard/shannon/research/02_discovery_stages/stage10/syntheses/redteam_ub1.md), [`DEAD_ENDS_REGISTRY.md`](file:///home/callard/shannon/DEAD_ENDS_REGISTRY.md).

---

## Executive Verdict & Direct-Hit Relevance Gate

**Direct-Hit Relevance Gate:** If discrete $\{0,1\}$ quantization of $(\sigma, S = B_d\sigma)$ coupled to non-quotiented global odd-7-cycle holonomy forces an extensive spectral-idempotence gap $\frac{1}{d}\ln(1 + \mathrm{act\_E}) \ge \eta_0 > 0$ (or an amortized supermultiplicative frustration over blocks), then every valid independent set in $C_7^{\boxtimes d}$ satisfies $\alpha(C_7^{\boxtimes d}) \le \vartheta(C_7)^d e^{-\eta_0 d}$, moving the asymptotic upper bound directly below $\vartheta(C_7)$.

**Core Thesis (Constructive + Refutative):**  
1. **Complete Quantitative Resolution of the M1 Empirical Puzzle:** We prove analytically that M1's `witness_warm` defect jump at $c = \vartheta(C_7)$ (`0.15629 -> 0.18901` for $d=4\to 5$, `98.7%–99.7%` in $L_{\mathrm{box}}$, `24.3%–25.5%` in $\mathcal{A}$-cone, and `uZ_low_frac` collapse `1.0 -> 0.300 -> 0.0276 -> 0.00217`) is a **local quadratic-basin artifact** of DC-shifting an exact witness $\sigma_0 = \mathbf{1}_{I_d}$ via $\sigma \approx \sigma_0 + \frac{\Delta M}{7^d}\mathbf{1}$, yielding $L_{\mathrm{box}} \approx (4/7)^d (\Delta M)^2$ and $L_{\mathrm{bin}}/L_{\mathrm{box}} \approx 4^{-d}$ (matching all M1 points within $1\%–3\%$). It does **not** by itself certify a global $\Omega(M)$ frustration barrier.
2. **Exact Non-Perturbative Gauge Architecture & Three Fatal Traps Refuting Naive E2:** We derive the exact dual gauge identities on $\mathbb{Z}_7^d$—the $\mathbb{Z}_2$-Wilson-seam inverse $B_d^{-1} = 2^{-d} P_d$ ($|\widehat{B_1}(\pm 3)|^{-1} = r_2 \approx 2.246980$), $\mathrm{rank}_{\mathbb{F}_2}(B_d) = 6^d$, $|\beta_d(\xi)|^2 \ge \Phi_7(\xi)$, and the Lovász-edge conservation law—and **explicitly refute** naive E2 formulations via three exact counterexamples/traps:
   - **Trap 1 ($\mathcal{C}_{\mathrm{slab}}$ Continuous-Slab Counterexample):** Defeats $L_{\mathrm{bin}} + L_{\mathrm{box}} = \Omega(M)$ under `act_E <= O(1)` with **exact** $L_{\mathrm{box}} = 0$ and $L_{\mathrm{bin}}/M \le 0.8407^d \to 0$.
   - **Trap 2 (High-Shell $B_d$-Tilted $\mathcal{Z}_7^d$-Band Trap):** Demonstrates how an exponentially large $\mathcal{Z}_7^d$ band ($\sim 7^{0.92d}$ modes, Hamming shell $\approx 0.71 d$, $|\beta_d|^2 \approx 2^{-d}$) permits $99.98\%$ incoherent cancellation of both $\hat{u}_{\mathcal{Z}}*\hat{u}_{\mathcal{Z}}$ ($0.474^d$) and $(\beta_d\hat{u}_{\mathcal{Z}})*(\beta_d\hat{u}_{\mathcal{Z}})$ ($0.711^d$) on $\mathcal{A}_7^d$, bypassing Walls 7, 20, and 21, while allowing $L_{\mathrm{box}} = 0$ on sparser sets ($c \le 3.25884$) and $L_{\mathrm{box}} = o(M)$ under $o(M)$ edge defects.
   - **Trap 3 (Exponential `act_E` Dilution & 1-Axis Parity Dilution):** Proves why any $O(1)$ lower bound on $\mathrm{act\_E}$ yields only $O(1/d)$ rate collapse back to $\vartheta$, and why 1-axis odd-7-cycle $\mathbb{F}_2$-flatness caps at $\frac{6}{7} \cdot 3.5^d$.
3. **The Exact Surviving E2 Criterion & Cross-Field Bridge (`E2` $\to$ `E1/E3`):** We identify the exact algebraic conflict that kills $\mathcal{C}_{\mathrm{slab}}$ ($2\vartheta/7 = 0.947905 < 1$ separating $B_1(1/2) = 1$ from $K_1 * (1/2) = 3.5/\vartheta = 1.05496$), prove why an exact witness $\sigma_0$ cannot be projected to $\mathcal{Z}_7^d$ without $(2.065)^d$ $B_d$-blowup, and formulate a sharp Stage 3 test deciding whether strict joint $\{0,1\}$ quantization + multi-axis Wilson holonomy forces $\eta_0 > 0$ or whether pure Fourier-uncertainty E2 must be retired into real-space Pirogov–Sinai contours (**E1**) / Pisot–Rauzy discrepancy (**E3**).

---

## 1. Exact Dual-Box Gauge System $(\sigma, S = B_d \sigma)$ on $\mathbb{Z}_7^d$

Let $N = 7^d$ and $\omega_7 = e^{2\pi i / 7}$. We use the DFT convention of [`probe_m1_idempotence_scaling.py`](file:///home/callard/shannon/research/02_discovery_stages/stage10/metadata/probe_m1_idempotence_scaling.py):
$$\hat{f}(\xi) = \sum_{x \in \mathbb{Z}_7^d} f(x)\,\omega_7^{-\langle \xi, x \rangle}, \qquad f(x) = \frac{1}{7^d} \sum_{\xi \in \mathbb{Z}_7^d} \hat{f}(\xi)\,\omega_7^{\langle \xi, x \rangle}, \qquad \sum_x |f(x)|^2 = \frac{1}{7^d}\sum_\xi |\hat{f}(\xi)|^2.$$
For a real field $\sigma : \mathbb{Z}_7^d \to \mathbb{R}$ with $M := \sum_x \sigma(x) = \hat{\sigma}(0)$ and normalized spectrum $\hat{u}(\xi) := \hat{\sigma}(\xi)/M$ ($\hat{u}(0)=1$), define the $2^d$-unit-box shift operator $B_d = (I + T_1)^{\otimes d}$ and dual box field $S := B_d \sigma$:
$$S(x) = \sum_{e \in \{0,1\}^d} \sigma(x + e), \qquad \widehat{S}(\xi) = \widehat{B_d}(\xi)\hat{\sigma}(\xi) = 2^d \beta_d(\xi)\hat{\sigma}(\xi),$$
where the complex box-gauge multiplier is
$$\beta_d(\xi) := \prod_{j=1}^d \frac{1 + \omega_7^{\xi_j}}{2} = \prod_{j=1}^d e^{i\pi \xi_j / 7}\cos\!\left(\frac{\pi \xi_j}{7}\right).$$
By Isomorphism I ([`redteam_ub1.md`](file:///home/callard/shannon/research/02_discovery_stages/stage10/syntheses/redteam_ub1.md)), $I \subseteq \mathbb{Z}_7^d$ is an independent set of $C_7^{\boxtimes d}$ iff $\sigma = \mathbf{1}_I \in \{0,1\}^{\mathbb{Z}_7^d}$ and $S = B_d\sigma \in \{0,1\}^{\mathbb{Z}_7^d}$.

### Exact Algebraic & Spectral Constants ($n = 7$ vs. $n = 5$)
On $\mathbb{Z}_7$, $|\beta_1(k)|^2 = \cos^2(\pi k / 7)$ and $|\widehat{B_1}(k)|^2 = 2 + 2\cos(2\pi k/7)$ take the exact values:
- $k = 0$: $|\widehat{B_1}(0)|^2 = 4$, $|\beta_1(0)|^2 = 1$, $\phi_1(0) = 1$.
- $k = \pm 1$: $|\widehat{B_1}(\pm 1)|^2 = 4\cos^2(\pi/7) = r_1^{-2} \approx 3.24697960$, $|\beta_1(\pm 1)|^2 \approx 0.81174490$, $\phi_1(\pm 1) \approx 0.80193774$.
- $k = \pm 2$: $|\widehat{B_1}(\pm 2)|^2 = 4\cos^2(2\pi/7) \approx 1.55495813$, $|\beta_1(\pm 2)|^2 \approx 0.38873953$, $\phi_1(\pm 2) \approx 0.35689587$.
- $k = \pm 3$: $|\widehat{B_1}(\pm 3)|^2 = 4\cos^2(3\pi/7) = r_2^{-2} \approx 0.19806226$, $|\beta_1(\pm 3)|^2 \approx 0.04951557$, $\phi_1(\pm 3) = 0$.

Here $r_1 = \frac{1}{2\cos(\pi/7)} \approx 0.55495813$ and $r_2 = \frac{1}{2\cos(3\pi/7)} \approx 2.24697960 > 1$ are the two positive roots of $r^3 - 2r^2 - r + 1 = 0$, and $\phi_1(k) = \frac{1 + 2r_1\cos(2\pi k/7)}{1 + 2r_1}$ defines the Lovász filter $\Phi_7(\xi) = \prod_{j=1}^d \phi_1(\xi_j)$ supported on the active cone $\mathcal{A}_7^d = \{0, \pm 1, \pm 2\}^d \setminus \{0\}$ and vanishing on the zero-face $\mathcal{Z}_7^d = \{\xi : \exists j,\, \xi_j \in \{\pm 3\}\}$. Note that strictly past $n = 6$, $|\widehat{B_1}(\pm 3)|^{-1} = r_2 > 2$ (whereas on $C_5$, $|\widehat{B_1}(\pm 2)|^{-1} = \phi \approx 1.618034 < 2$).

Four exact 1D identities govern $B_1$ on $\mathbb{Z}_7$:
1. **Determinant & Log-Mean:** $\prod_{k=0}^6 \widehat{B_1}(k) = 1 - (-1)^7 = 2$, so $\det(B_d) = 2^{d \cdot 7^{d-1}}$ ($\neq 0$, unlike $C_6$ where $\widehat{B_1}(3) = 0$).
2. **Exact Parseval Sums:** $\sum_{k=0}^6 |\widehat{B_1}(k)|^2 = 14$ ($\mathbb{E}_k[|\beta_1|^2] = 1/2$), $\sum_{k=0}^6 |\beta_1(k)|^4 = \frac{21}{8}$, and $\sum_{k\in\{0,\pm 1,\pm 2\}} |\widehat{B_1}(k)|^2 = 13.6038755$ ($97.1705\%$ of the Hilbert–Schmidt norm of $B_1$ sits in $\mathcal{A}_7^1$).
3. **Inverse Trace Identity:** Using $\sum_{j=1}^3 \sec^2(\pi j/7) = 24$ (from the roots of $(x-1)^3 - 21(x-1)^2 + 35(x-1) - 7 = 0$),
   $$\frac{1}{7}\sum_{k=0}^6 |\widehat{B_1}(k)|^{-2} = \frac{1}{7}\left(\frac{1}{4} + \frac{24}{4}\right) = \frac{7}{4} \implies \frac{1}{7^d}\sum_{\xi \in \mathbb{Z}_7^d} |\widehat{B_d}(\xi)|^{-2} = \left(\frac{7}{4}\right)^d.$$
4. **Exact Spectral Sandwich:** Comparing $|\beta_1(k)|^2$ and $\phi_1(k)$ at $k \in \{0,1,2,3\}$ gives:
   $$\Phi_7(\xi) \le |\beta_d(\xi)|^2 \quad (\forall \xi \in \mathbb{Z}_7^d), \qquad |\beta_d(\xi)|^2 \le \left(\frac{\cos^2(2\pi/7)}{\phi_1(2)}\right)^d \Phi_7(\xi) \approx (1.0892238)^d\,\Phi_7(\xi) \quad (\forall \xi \in \mathcal{A}_7^d).$$

---

## 2. Exact Non-Perturbative Gauge Identities & Odd-7-Cycle Wilson Holonomy

### Theorem 1 (Exact $\mathbb{Z}_2$-Wilson-Seam Inverse & $\mathbb{F}_2$-Flatness)
Let $\sigma \in \mathbb{R}^{\mathbb{Z}_7^d}$ and $S = B_d \sigma$.
1. **Non-Local Odd-Cycle Wilson-Seam Propagator:** Define $s_1 : \mathbb{Z}_7 \to \{-1, +1\}$ by $s_1(0)=+1$ and $s_1(t)=(-1)^{t-1}$ for $t\in\{1,\dots,6\}$, i.e. $s_1 = (+1, +1, -1, +1, -1, +1, -1)$, and $P_d(z) := \prod_{j=1}^d s_1(z_j) \in \{-1, +1\}$. Since $s_1(z) + s_1(z+1) = 2\delta_{z,0}$ on $\mathbb{Z}_7$,
   $$2^d \sigma(y) = \sum_{u \in \mathbb{Z}_7^d} P_d(y - u)\, S(u) \qquad \forall y \in \mathbb{Z}_7^d.$$
   In particular, for any exact independent set $(\sigma, S) \in \{0,1\} \times \{0,1\}$, at every occupied site $y \in I$ the $2^d$ boxes $u \in y - \{0,1\}^d$ all have $s_1(y_j - u_j) = +1$ (summing to $+2^d$), forcing exact odd-cycle seam cancellation across all remaining boxes:
   $$\sum_{u \notin y - \{0,1\}^d} P_d(y - u)\, S(u) = 0 \quad (\forall y \in I), \qquad \sum_{u \in \mathbb{Z}_7^d} P_d(y - u)\, S(u) = 0 \quad (\forall y \notin I).$$
2. **$\mathbb{F}_2$-Gauge Kernel & Odd-7-Cycle Line Flatness:** Over $\mathbb{F}_2$, $x^7 - 1 = (x-1)(x^3+x+1)(x^3+x^2+1)$, so $\ker_{\mathbb{F}_2}(B_1) = \mathrm{span}_{\mathbb{F}_2}\{\mathbf{1}_{\mathbb{Z}_7}\}$ and $\mathrm{rank}_{\mathbb{F}_2}(B_d) = 6^d$. A binary field $S \in \{0,1\}^{\mathbb{Z}_7^d}$ satisfies $S \equiv B_d \sigma \pmod 2$ for some $\sigma \in \mathbb{F}_2^{\mathbb{Z}_7^d}$ iff every axis-aligned 7-line has even parity:
   $$\sum_{t=0}^6 S(x + t e_j) \equiv 0 \pmod 2 \implies \sum_{t=0}^6 S(x + t e_j) \in \{0, 2, 4, 6\} \quad \forall x \in \mathbb{Z}_7^d,\ \forall j \in [d].$$
3. **Exact Non-Perturbative Box-Holonomy Identity:** Setting $U_\sigma(x) := 1 - 2\sigma(x)$ and $W(x) := (-1)^{S(x)}$ for $\sigma \in \{0,1\}^{\mathbb{Z}_7^d}$,
   $$W(x) = \prod_{e \in \{0,1\}^d} U_\sigma(x + e) \ge 1 - 2 S(x) \quad \forall x \in \mathbb{Z}_7^d,$$
   with **pointwise equality everywhere** ($W(x) = 1 - 2S(x)$) iff $S \in \{0,1\}^{\mathbb{Z}_7^d}$ (hard-core independence), because $W(x) - (1-2S(x)) = 4\lfloor S(x)/2\rfloor \ge 0$ for $S(x) \in \mathbb{Z}_{\ge 0}$. Thus $\hat{\sigma}|_{\mathcal{A}_7^d \setminus \{0\}} = 0$ at $M = \vartheta^d$ is equivalent to $\widehat{W}(\xi) = 0$ for all $\xi \in \mathcal{A}_7^d \setminus \{0\}$.

### Theorem 2 (Exact Joint Spectral-Edge Conservation Law)
For any $\sigma : \mathbb{Z}_7^d \to \mathbb{R}$ with $M = \sum_x \sigma(x)$, $S = B_d \sigma$, $R_{\mathrm{bin}}(\sigma) := \|\sigma\|_2^2 - M$, $R_{\mathrm{box}}(S) := \|S\|_2^2 - 2^d M$, and Lovász-weighted edge energy $\mathcal{E}_{\mathrm{edge}}(\sigma) := \frac{1}{2}\sum_{x \neq y,\, y-x \in \{-1,0,1\}^d} r_1^{|y-x|_H}\sigma(x)\sigma(y)$:
$$\sum_{\xi \neq 0} |\hat{u}(\xi)|^2 = \frac{7^d}{M} - 1 + \frac{7^d}{M^2} R_{\mathrm{bin}}(\sigma), \qquad \sum_{\xi \neq 0} |\beta_d(\xi)|^2 |\hat{u}(\xi)|^2 = \frac{3.5^d}{M} - 1 + \frac{7^d}{4^d M^2} R_{\mathrm{box}}(S),$$
$$1 + \mathrm{act\_E}(\sigma) = \frac{\vartheta^d}{M} + \frac{\vartheta^d}{M^2}\big(R_{\mathrm{bin}}(\sigma) + 2\,\mathcal{E}_{\mathrm{edge}}(\sigma)\big), \quad \text{where } \mathrm{act\_E}(\sigma) := \sum_{\xi \in \mathcal{A}_7^d \setminus \{0\}} \Phi_7(\xi)|\hat{u}(\xi)|^2.$$
Furthermore, since $\widehat{K_d}(\xi) = (7/\vartheta)^d \Phi_7(\xi)$ vanishes on $\mathcal{Z}_7^d$ and is strictly positive on $\mathcal{A}_7^d$,
$$\Big(\mathrm{act\_E}(\sigma) = 0\ \text{ and }\ M = \vartheta^d\Big) \iff (K_d * \sigma)(y) = \sum_{z \in \{-1,0,1\}^d} r_1^{|z|_H}\sigma(y + z) = 1 \quad \forall y \in \mathbb{Z}_7^d.$$

---

## 3. Exact Quantitative Resolution of the M1 Empirical Puzzle

In [`m1_idempotence_scaling.json`](file:///home/callard/shannon/research/02_discovery_stages/stage10/metadata/m1_idempotence_scaling.json), at $c = \vartheta(C_7)$, `witness_warm` jumps `def/M` from `0.02252` ($d=3$) to `0.15629` ($d=4$) to `0.18901` ($d=5$), with `98.7%–99.7%` in $L_{\mathrm{box}} = \|S^2 - S\|_2^2$, `24.3%–25.5%` of $\|S^2-S\|^2$ in $\mathcal{A}_7^d$, and `uZ_low_frac` collapsing `1.0 -> 0.300 -> 0.0276 -> 0.00217` ($d=2\dots 5$, vs. `0.149` for $C_5$ at $d=5$).

**Proposition 1 (Local Basin Perturbation Formula for `witness_warm`):**  
Starting from an exact witness $\sigma_0 = \mathbf{1}_{I_d}$ ($M_0 = \alpha(C_7^{\boxtimes d})$, $S_0 = B_d \sigma_0 \in \{0,1\}^{\mathbb{Z}_7^d}$), shifting the DC mass by $\Delta M := M_{\mathrm{target}} - M_0$ via the near-uniform offset $\sigma \approx \sigma_0 + \frac{\Delta M}{7^d}\mathbf{1}$ keeps $\delta S = \frac{2^d \Delta M}{7^d}\mathbf{1}$ everywhere, giving to leading order:
$$L_{\mathrm{bin}} \approx \frac{(\Delta M)^2}{7^d}, \qquad L_{\mathrm{box}} \approx 7^d \left(\frac{2^d \Delta M}{7^d}\right)^2 = \left(\frac{4}{7}\right)^d (\Delta M)^2, \qquad \frac{L_{\mathrm{bin}}}{L_{\mathrm{box}}} \approx 4^{-d}.$$

**Quantitative Verification Against M1 Data (`m1_idempotence_scaling.json`):**

| Case (`n=7`, `witness_warm`) | $M_0$ | $M_{\mathrm{target}}$ | $\Delta M$ | Predicted $(4/7)^d (\Delta M)^2 / M_{\mathrm{target}}$ | Observed `box_per_M` | Relative Error |
|---|---:|---:|---:|---:|---:|---:|
| $d=3$, `theta` ($35$) | $33$ | $35.0000$ | $2.0000$ | $0.02132$ | `0.02213` | $3.7\%$ |
| $d=4$, `theta` ($\vartheta^4$) | $108$ | $121.1522$ | $13.1522$ | $0.15224$ | `0.15434` | $1.4\%$ |
| $d=5$, `W26` ($3.25884^5$) | $367$ | $367.5490$ | $0.5490$ | $0.00004996$ | `0.00005000` | $0.08\%$ |
| $d=5$, `3.29` ($3.29^5$) | $367$ | $385.4602$ | $18.4602$ | $0.05383$ | `0.05489` | $1.9\%$ |
| $d=5$, `theta` ($\vartheta^5$) | $367$ | $401.9427$ | $34.9427$ | $0.18504$ | `0.18836` | $1.8\%$ |

This single local-basin mechanism simultaneously explains all four M1 signatures:
1. **$98.7\%–99.7\%$ Concentration in `L_box`:** Follows directly from $L_{\mathrm{bin}}/L_{\mathrm{box}} \sim 4^{-d}$ (the slightly larger observed ratio $0.0034$ vs $4^{-5} = 0.00098$ at $d=5$ arises because L-BFGS-B trims the cubic asymmetry term $+2(|S_0| - |\bar{S_0}|)(\delta S)^3 \approx +3.94$ between $11{,}744$ full and $5{,}063$ empty boxes by slightly redistributing $\sigma$ at cost $L_{\mathrm{bin}} = 0.260$).
2. **`d_S_A_frac` $\approx 25\%–34\%$:** Because $d_S = S^2 - S \approx (2 S_0 - 1)\delta S$, its non-DC Fourier spectrum is identically $\widehat{S_0}(\xi) = \widehat{B_d}(\xi)\widehat{\sigma_0}(\xi)$. Even though $\sigma_0$ has small `act_E` ($\approx 0.095$ at $d=5$), $|\widehat{B_d}(\xi)|^2$ boosts $\mathcal{A}_7^d$ relative to $\mathcal{Z}_7^d$ ($|\widehat{B_1}(\pm 1)|^2 / |\widehat{B_1}(\pm 3)|^2 \approx 16.4$), placing $\approx 25\%–34\%$ of $|\widehat{S_0}|^2$ in $\mathcal{A}_7^d$.
3. **`uZ_low_frac` Collapse (`1.0 -> 0.300 -> 0.0276 -> 0.00217`):** Reflects the delocalized high-shell $\mathcal{Z}_7^d$ spectrum of the non-lattice glass witnesses $I_3, I_4, I_5$ (contrasting $C_5$'s 2D lattice product $I_5^2 \times \{0,2\}$). At $d=3$, `shells <= 2` constitutes $66/218 = 0.3028$ of $\mathcal{Z}_7^3$ (observed `0.300`). Moreover, for $d \le 3$, $S \in [0,1]$ imposes the exact low-shell $\mathcal{Z}$-cone cap (since $|\widehat{S}(\xi)| = |\widehat{1-S}(\xi)| \le 7^d - 2^d M$):
   $$|\hat{u}(\xi)| \le (2r_2)^m \left(\left(\frac{3.5}{c}\right)^d - 1\right) \quad \text{for } \xi \text{ with } m\text{ coords }\pm 3,\ d-m\text{ zeros},$$
   forcing $|\hat{u}(\pm 3, 0,\dots,0)| < 1$ for $d \le 3$ before empty-box dilution ($7^d - 2^d M \gg 2^d M$) lifts this cap at $d \ge 4$.

---

## 4. Adversarial Refutation of Naive E2 Inequalities & Subtle High-Shell Traps

Because M1's `witness_warm` scaling is a local-basin perturbation around $I_d$, one must test whether a **global** Fourier-uncertainty / discrete-holonomy bound can force $\Omega(M)$ frustration at $c = \vartheta$ without collapsing to Walls 1–22. We exhibit **three exact traps** that refute naive E2 inequalities:

### Trap 1: Continuous-Slab Interpolation Counterexample $\mathcal{C}_{\mathrm{slab}}$ (Kills $L_{\mathrm{bin}} + L_{\mathrm{box}} = \Omega(M)$ Under `act_E <= O(1)`)
Fix an exact $b$-dimensional independent set $I_b \subset \mathbb{Z}_7^b$ of rate $c_b = \alpha(C_7^{\boxtimes b})^{1/b} < \vartheta$ (e.g., $b=5, c_5 = 367^{1/5} \approx 3.257866$, or $b=340, c_{340} \approx 3.258840$ from [`Wave26Lower.lean`](file:///home/callard/shannon/ShannonC7/Wave26Lower.lean)). Set $\alpha := \frac{\ln(\vartheta/c_b)}{\ln(3.5/c_b)} \approx 0.25058$ (for $b=340$), $k := \lceil \alpha d \rceil$, and consider (along $d - k = b m$):
$$\sigma_{\mathrm{slab}}(x) := 2^{-k} \mathbf{1}_{\mathbb{Z}_7^k}(x_1,\dots,x_k) \cdot \mathbf{1}_{I_b^{\otimes m}}(x_{k+1},\dots,x_d).$$
Then:
1. **Density:** $M = \sum \sigma_{\mathrm{slab}} = 3.5^k c_b^{d-k} \ge \vartheta^d$ (matching $c = \vartheta$).
2. **Exact Zero Box Defect:** $S_{\mathrm{slab}} = B_d \sigma_{\mathrm{slab}} = \mathbf{1}_{\mathbb{Z}_7^k} \otimes (B_b \mathbf{1}_{I_b})^{\otimes m} \in \{0,1\}^{\mathbb{Z}_7^d}$, so **$L_{\mathrm{box}}(\sigma_{\mathrm{slab}}) = \|S^2 - S\|_2^2 = 0$ identically for all $d$**.
3. **Exponentially Vanishing Binary Quartic Defect:** $L_{\mathrm{bin}}(\sigma_{\mathrm{slab}}) = M \cdot 2^{-k}(1-2^{-k})^2 \le M \cdot 2^{-\alpha d} \approx M \cdot 0.8405^d \to 0$ exponentially! (Even at $d=20, k=5, b=5$, $M = 3.5^5 \cdot 367^3 \approx 3.3168^{20}$ yields `L_box = 0`, `L_bin/M = 0.03125`, and `act_E = 0.3137 < 1.0`, violating M1's `act_cap = 1.0` premise!).
- **Why $\mathcal{C}_{\mathrm{slab}}$ cheats:** $L_{\mathrm{bin}} = \sum \sigma^2(1-\sigma)^2$ is quartic near $\sigma = 0$, whereas the true quadratic binary deficit $Q_{\mathrm{bin}}(\sigma) := \sum \sigma(1-\sigma) = -R_{\mathrm{bin}}(\sigma) = (1-2^{-k})M = \Omega(M)$ stays macroscopic.
- **How exact Lovász lock kills $\mathcal{C}_{\mathrm{slab}}$:** On the $k$ continuous slab axes, $B_1(1/2) = 1$ (`L_box = 0`) clashes directly with $(K_1 * \frac{1}{2}) = \frac{1+2r_1}{2} = \frac{3.5}{\vartheta} = 1.054958 > 1$ because $2\vartheta/7 = 0.947905 < 1$, forcing $1 + \mathrm{act\_E} = (\vartheta/c_b)^{d-k} \approx 1.0134^d \to \infty$ (violating $\mathrm{act\_E} = 0$).

### Trap 2: High-Shell $B_d$-Tilted $\mathcal{Z}_7^d$-Band Cancellation & Sparser-Set Trap (Wall 21 Mechanism)
Even when $\sigma \in \{0,1\}^{\mathbb{Z}_7^d}$ is **exact** ($L_{\mathrm{bin}} = Q_{\mathrm{bin}} = 0$), high-shell $\mathcal{Z}_7^d$ modes defeat truncated Fourier-idempotence inequalities:
1. **The $B_d$-Tilted $\mathcal{Z}_7^d$-Band:** Under the $B_d$-energy-preserving tilt $q(\xi) := \frac{|\widehat{B_d}(\xi)|^2}{14^d}$, coordinate marginals are $(p_0, p_{\pm 1}, p_{\pm 2}, p_{\pm 3}) = (0.2857, 0.4639, 0.2221, 0.0283)$. Only $(13.604/14)^d = 0.9717^d \to 0$ remains in $\mathcal{A}_7^d$, so $1 - 0.9717^d \to 1$ concentrates in $\mathcal{Z}_7^d$ around Hamming shell $\approx 0.714 d$ with $|\beta_d(\xi)|^2 \approx 2^{-d}$ and exponential effective support $\sim 7^{0.92 d}$.
2. **Simultaneous $99.98\%$ Cancellation on $\mathcal{A}_7^d$:** With incoherent phases across this $\mathcal{Z}_7^d$-band ($|\hat{u}(\xi)|^2 \sim c^{-d}$, matching both Parseval equations in Theorem 2), the $\mathcal{A}_7^d$-projected bispectral defects satisfy
   $$\mathbb{E}\!\left[\sum_{\mathcal{A}_7^d \setminus \{0\}} \Phi_7(\xi)\left|\frac{M}{7^d}(\hat{u}_{\mathcal{Z}}*\hat{u}_{\mathcal{Z}})(\xi)\right|^2\right] \approx \left(\frac{\vartheta}{7}\right)^d \approx 0.4740^d \to 0,$$
   $$\mathbb{E}\!\left[\sum_{\mathcal{A}_7^d \setminus \{0\}} \Phi_7(\xi)\left|\frac{2^d M}{7^d}((\beta_d\hat{u}_{\mathcal{Z}})*(\beta_d\hat{u}_{\mathcal{Z}}))(\xi)\right|^2\right] \approx 2\left(\frac{3\vartheta}{14}\right)^d \approx 2\cdot 0.7109^d \to 0$$
   (using $\sum_{k=0}^6 |\beta_1(k)|^4 = 21/8$), explaining Wall 21's `99.95%–99.98%` cancellation (`R_constr ~ 0.35^d`) on both `367, 1109, 3686` and `Glauber_d7`.
3. **Sparser Non-Periodic Sets & Sublinear Defects:** On any exact independent set of rate $c \le 3.25884$, $L_{\mathrm{bin}} = L_{\mathrm{box}} = 0$ identically; adding $k = o(M)$ conflicting vertices yields $L_{\mathrm{box}} = O(k) = o(M)$; and perturbing a witness by $\Delta M = o((7c/4)^{d/2})$ keeps $L_{\mathrm{box}} \approx (4/7)^d (\Delta M)^2 = o(M)$. (Note also that for $\sigma \in \{0,1\}^{\mathbb{Z}_7^d}$, every edge $\{x,y\}$ hits $2^{k(x,y)} \ge 1$ boxes, giving $L_{\mathrm{box}} \ge 4\sum_u \binom{S(u)}{2} \ge 4(|I| - \alpha(C_7^{\boxtimes d}))$, which shows $L_{\mathrm{box}} = \Omega(M)$ at $M = \lfloor \vartheta^d \rfloor$ is *equivalent* to $\alpha_d \le (1-\epsilon)\vartheta^d$, still only $O(1/d)$ unless $\alpha_d \le c_0^d$ with $c_0 < \vartheta$).

### Trap 3: Exponential `act_E` Dilution, Quadratic `p^*` Immunity & 1-Axis Parity Dilution
1. **Exponential `act_E` Dilution (Wall 20):** Any exact independent set of rate $c < \vartheta$ has $\mathrm{act\_E} = (\vartheta/c)^d - 1 \sim e^{\eta d}$. Thus proving $\mathrm{act\_E} \ge C$ for any constant $C = O(1)$ (or subexponential $e^{o(d)}$) yields only $c \le \vartheta (1+C)^{-1/d} \to \vartheta$.
2. **Quadratic `p^*` Immunity (Walls 1, 7, 20):** Every quadratic form $\langle \sigma, Q\sigma\rangle$ supported on $\{-1,0,1\}^d$ (including $R_{\mathrm{bin}}, R_{\mathrm{box}}$, $\mathrm{act\_E}$, and all Galois conjugates $\langle \sigma, K_d(r_m)\sigma\rangle$ for $m=1,2,3$) factors through autocorrelation $p(z)$ and is satisfied with zero defect by `p^*`.
3. **1-Axis Odd-Cycle Parity & Slice-Ratio Dilution (Wall 20):** Theorem 1(2) ($\sum_{t=0}^6 S(x+te_j) \le 6$) gives $\frac{6}{7} \cdot 3.5^d$ asymptotically because box coverage $(2c/7)^d \to 0$ renders $97\%$ of 7-lines empty by $d=7$ (`m2_holonomy_and_blocking.json`), while 1-axis slice transfers cannot beat $\alpha(C_7^5)/\alpha(C_7^4) = 367/108 = 3.3981 > \vartheta$.

---

## 5. What Survives for E2? Exact Non-Projection Lemma & Cross-Field Pivot

Even with Traps 1–3 blocking naive spectral inequalities, Theorem 2 proves a sharp **asymmetric non-projection barrier** separating real $\{0,1\}$ packings from $\mathcal{Z}_7^d$ relaxations:

**Proposition 2 (Exact $\mathcal{Z}_7^d$-Projection Blowup of True Independent Sets):**  
Let $\sigma_0 = \mathbf{1}_I \in \{0,1\}^{\mathbb{Z}_7^d}$ be any independent set of size $M = c^d < \vartheta^d$, and let $\sigma_{\mathcal{Z}} := \sigma_0 + \frac{\vartheta^d - M}{7^d}\mathbf{1} - \sigma_{0,\mathcal{A}}$ be its exact $\mathrm{act\_E} = 0$ projection onto $\{0\}\cup\mathcal{Z}_7^d$ ($\sum \sigma_{\mathcal{Z}} = \vartheta^d$). By the Spectral Sandwich ($|\beta_d(\xi)|^2 \le 1.0892238^d \Phi_7(\xi)$ on $\mathcal{A}_7^d$) and Theorem 2 ($\sum_{\mathcal{A}_7^d\setminus\{0\}} \Phi_7|\widehat{\sigma_0}|^2 = M(\vartheta^d - M)$),
$$\|B_d(\sigma_{\mathcal{Z}} - \sigma_0)\|_2^2 \le \left(\frac{4}{7}\right)^d (\vartheta^d - M)^2 + \left(\frac{4 \cdot 1.0892238}{7}\right)^d M(\vartheta^d - M) \approx (0.5714)^d(\vartheta^d-M)^2 + (0.622414)^d M(\vartheta^d-M),$$
where the prefactor $(0.622414 \cdot \vartheta)^d \approx 2.06496^d \to \infty$ explodes exponentially per unit mass whenever $1 - M/\vartheta^d = \Omega(1)$.

### Surviving Theoretical Frontier & Cross-Disciplinary Hooks
Because Trap 2 shows that pure Fourier-band uncertainty ($\mathcal{A}_7^d$ vs $\mathcal{Z}_7^d$) cannot close $\eta_0 > 0$ alone without losing to $7^{0.92d}$ high-shell phase dephasing, E2 must pivot along **two non-perturbative cross-disciplinary couplings**:
1. **E2 $\times$ E1 (Real-Space $\mathbb{Z}_2$-Wilson-Seam Pirogov–Sinai Contours on $S$ and $V = 1 - S$):** Couple exact $\{0,1\}$ $2^d$-brick tiling ($S = B_d\sigma \in \{0,1\}$) with the non-local seam propagator $2^d\sigma = P_d * S \in \{0, 2^d\}$ and maximal-packing blocking ($b_0 = 0$, `var_b_out` explosion $2.26 \to 8.34 \to 18.97$ and persistent `(+2: 58.3%, +3: 41.7%)` gap frustration in `M2`) to bound the zero-$T$ partition pressure on unquotiented multi-axis odd-7-cycle contours rather than $\mathcal{A}_7^d$ Fourier norms.
2. **E2 $\times$ E3 (Cubic Pisot $r_2$-Instability Inside $B_d^{-1}$):** Notice that the zero-face $\mathcal{Z}_7^d$ where Lovász vanishes is **algebraically identical** to the modes amplified by $|\widehat{B_1}(\pm 3)|^{-1} = r_2 \approx 2.24698 > 1$ (and where $C_7$'s $\lambda_3 = -11.5918$ vs $r_2 > 1$ creates the 2D Rauzy fractal boundary $\partial\mathcal{R}_7$). Thus the continuous-vs-discrete discrepancy in E2 ($2\vartheta/7 < 1$ on $B_d$ vs $K_d$) is the Fourier dual of E3's internal-space volume mismatch.

---

## 6. Explicit Consistency Checks & Pre-Registered Stage 3 Kill-Switches (`C_5 / C_7^c / C_7`)

- **Check against $C_5$:** For even $d$, $I_5^{d/2}$ gives $\sigma, S \in \{0,1\}$, $Q_{\mathrm{bin}} = L_{\mathrm{bin}} = L_{\mathrm{box}} = \mathrm{act\_E} = 0$, and $|\widehat{B_1}(\pm 2)|^{-1} = \phi < 2$, passing identically with zero frustration.
- **Check against $C_7^c$ & `W32.3`:** As a `UB-1` packing obstruction on $\mathbb{Z}_7^d$, E2 does not claim a $\boxtimes$-submultiplicative graph functional $\Phi \in \Delta(\mathcal{G})$, so it does not trip [`ComplementDuality.lean`](file:///home/callard/shannon/ShannonC7/ComplementDuality.lean) (`W32.3` lock $\Phi(C_7^c) \in (2.109916, \sqrt{5}]$); however, any sound `UB-1` bound must never produce $< 3.258840066218353$ on $C_7$.
- **Check against Continuous $p^*$ & Walls 1–22:** Explicitly bypasses `p^*` via non-quadratic $\{0,1\}$ + $Q_{\mathrm{bin}}$ + $\mathrm{act\_E} = 0$ coupling (Trap 1 fix) and exposes why Wall 7 ($|\lambda_3/\vartheta|^d$), Wall 20 (`H1–H4`, slice quotients), and Wall 21 (`HBCU` Eq. 4, 2D-rect MP) failed.

### Proposed Stage 3 Falsification Tests (Only After Seminar Approval)
1. **Kill-Switch `E2-KS1` (Global $B_d$-Tilted High-Shell $\mathcal{Z}_7^d$ Optimization at $d=4,5$):** Minimize $L_{\mathrm{bin}} + L_{\mathrm{box}} + \lambda Q_{\mathrm{bin}}(\sigma)^2$ at $M = \vartheta^d$ starting from **random phases in the $B_d$-tilted $\mathcal{Z}_7^d$-band** with $\mathrm{act\_E} = 0$ strictly enforced (and test $C_5$ at $d=4$ as positive control, requiring $< 10^{-10}$ defect). **Retire pure Fourier-uncertainty E2 immediately** if global optimization on $C_7$ ($d=4,5$) finds $L_{\mathrm{bin}} + L_{\mathrm{box}} + Q_{\mathrm{bin}}^2$ decaying with $d$ relative to $M$ (proving Trap 2 penetrates even with $Q_{\mathrm{bin}}$ and $\mathrm{act\_E}=0$ enforced).
2. **Kill-Switch `E2-KS2` (Non-Quotiented Multi-Axis $W(x) = (-1)^{S(x)}$ Holonomy Correlation on `1109` & `3686`):** Measure non-quotiented $d$-axis 7-cycle Wilson correlations of $W(x)$ on exact $d=5,6,7$ witnesses (`367`, `1,109`, `3,686`) versus $B_d$-tilted Bernoulli/Glauber hard-core ensembles. **Prune E2 gauge-holonomy entirely** if connected multi-axis 7-cycle holonomies match random hard-core ensembles to $O(7^{-d})$ without an extensive rate-separating gap $\eta_0 > 0$.

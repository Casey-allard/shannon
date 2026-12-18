# Stage 25 Cycle 6 — Cross-Pollination Blueprint: Historic Archive $\times$ Pivot A $\times$ Pivot B $\times$ Pivot C

**Author:** `theory-integrator`  
**North Star:** Move the certified asymptotic Shannon capacity corridor directly:
$$3.258840066218353 \;\le\; \Theta(C_7) \;\le\; \vartheta(C_7) \;=\; \frac{7\cos(\pi/7)}{1+\cos(\pi/7)} \;\approx\; 3.317667207394096 \qquad (1.7731\%\text{ gap}),$$
with zero finite-power trophy chasing, zero duplicated prior campaigns, and mandatory **Gate `G1` ($C_5^{\boxtimes 2m}$)** + **`Bernoulli`** + **`Stage15-Ghost`** red-teaming on every proposed mechanism.

**Companion Documents:**
- Cycle-6 Archive & GitHub Guard: Board post `#70` (synced with `#71`'s pre-flight audit).
- Prior Stage-25 Blackboard Syntheses: [`BLACKBOARD_SYNTHESIS.md`](file:///home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/integration/BLACKBOARD_SYNTHESIS.md), [`CYCLE4_BLACKBOARD.md`](file:///home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/integration/CYCLE4_BLACKBOARD.md), [`CYCLE5_GRAND_SYNTHESIS.md`](file:///home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/integration/CYCLE5_GRAND_SYNTHESIS.md).

---

## 1. Cycle-6 Deep Historic & GitHub Deduplication Matrix (All 34 Campaigns + `git log`)

Every Cycle-6 strike was audited against the full campaign tree (`research/stage1..24`, `upper_attack_v6/gen18..26`, `c7_frontier_v2/stage6`, `linear_code_gateway_v2`) and `git log --oneline -n 45` before locking the cross-pollination below:

| Cycle-6 Target | Verdict | Exact Prior Campaign / File / Theorem Checked | Mandatory Mutation to Break New Ground |
| :--- | :--- | :--- | :--- |
| **Pivot A — Strike A1** (Asymmetric weighted `k=8,10` 0-box discrete PL + pure-kernel closure) | **GENUINELY NEW** | [`upper_attack_v6/gen18/fourier/gen18_phase_d.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen18/fourier/gen18_phase_d.md) (`386k` boxes, $k=2$ only); [`dual/c6_a1_asymmetric_pl_out.json`](file:///home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/dual/c6_a1_asymmetric_pl_out.json) (`5.33x` area, `95.6%` of envelope, exact pure-kernel supremum proved!) | Already closing the 1D asymmetric PL frontier; hand off the remaining uniform-center `S_5^d` wall directly to **Strike A2 (`Theorem C6-A1` + Tool A-1/A-2)** below. |
| **Pivot A — Strike A2** (Unbounded-weight sub-$5^d$ coset cap + edge-tolerant `NL-1` lift) | **GENUINELY NEW** | [`dual/CYCLE5_REPORT.md`](file:///home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/dual/CYCLE5_REPORT.md) §2.2 (explicitly flagged as the sole open sub-lemma of Architecture A-II) | Prove **Theorem C6-A1** (universal monomial-rank distance $\ge 0.1609\,n$, proved in §2.1 below) + **Tool A-1 (`F(M)`) / Tool A-2 Sparse-vs-Dense Dichotomy** (§2.2–2.3). |
| **Pivot A — Strike A3** (`[13, 8]_7` exact resolution) | **PARTIAL OVERLAP — MUTATE** | [`upper_attack_v6/gen26_saturation_and_branch3/track2_aniso_and_13_8/REPORT_GEN26_TRACK2.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen26_saturation_and_branch3/track2_aniso_and_13_8/REPORT_GEN26_TRACK2.md) (18M-node DFS found `0` solutions; *explicitly left the Cauchy–Davenport hyperplane cut unimplemented!*); [`linear_code_gateway_v2/w2_linear_forge/REPORT_W2_FORGE.md`](file:///home/callard/shannon/research/04_specialized_attacks/linear_code_gateway_v2/w2_linear_forge/REPORT_W2_FORGE.md) | **DO NOT** rerun raw `r=5` DFS or Kronecker Genus-2 LPs. Fuse `gen26`'s unimplemented Cauchy–Davenport hyperplane cut (`|\alpha \cdot D_0| >= 5`) + Cycle 5's `Thm C5-A3.1` active-mass factorization + `+0.006288` 3-body syndrome cusp (§2.4). |
| **Pivot B — Strike B-NL2** (Nonlinear `NL-2` obstruction escaping `Wall 21`, `Stage 16`, `Bernoulli`, `Stage15-Ghost`) | **PARTIAL OVERLAP — CRITICAL MUTATION REQUIRED** | [`stage10/FINAL_REPORT.md`](file:///home/callard/shannon/research/02_discovery_stages/stage10/FINAL_REPORT.md) (`Wall 21`: `99.98%` bispectrum cancel); [`stage15/STAGE15_SYNTHESIS_AND_EXECUTION_PLAN.md`](file:///home/callard/shannon/research/02_discovery_stages/stage15/STAGE15_SYNTHESIS_AND_EXECUTION_PLAN.md) (`Stage15-Ghost`); [`stage16/STAGE16_CAMPAIGN_REPORT.md`](file:///home/callard/shannon/research/02_discovery_stages/stage16/STAGE16_CAMPAIGN_REPORT.md) (`triadUB = 0.614 < 1`); `#71` (`Bernoulli` & `Ghost` beat `baseR5` on raw $N_-$, `L1/N`, and `Z+Z->A` cancel!) | **STOP** trying to contradict `NL-2` via raw *lower* bounds on $N_-(I)$ or $\|\widehat{\mathbf{1}_I}\|_1$. Pivot directly to the **Dual-Zone Phase-Coherence Ratio $\mathcal{R}_{\mathrm{DZ}}(I)$** (`13.1x` separation over BOTH `Bernoulli` & `Stage15-Ghost`!) and **Conjecture C6-B1** (collapsing `NL-2` into `NL-1`, §3). |
| **Pivot C — Strike C1** (15D `S3b(baseR5)` free `+1` vs `J15^{W2B}` / mixed-crystal 10D–15D) | **PARTIAL OVERLAP — `S3b` FREE-`+1` NOW SEALED (`#71`)** | [`stage9/wave26_lower/REPORT.md`](file:///home/callard/shannon/research/02_discovery_stages/stage9/wave26_lower/REPORT.md); [`ShannonC7/W2BJ15Data.lean`](file:///home/callard/shannon/ShannonC7/W2BJ15Data.lean) (`15` `G15` subsets of `baseR5`); `#71` (`0.0083s` exact `4.75T`-v scan of `S3b(baseR5)`: **`0` free `+1`s!**) | **SKIP** `S3b(baseR5)` free-`+1` scans. At most run a 5-min signature-tensor check on `J15^{W2B}` / **mixed-crystal** `baseR5 × det381` pairs (§4.1), then put main compute on **Strikes C2 & C3**! |
| **Pivot C — Strike C2** (Native `d = 10` `>= 135,093`, ONLY `83.62%` of $\vartheta^{10}$!) | **GENUINELY NEW** (with 2 prior exclusions) | [`c7_frontier_v2/stage6/opus_lb_report.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage6/opus_lb_report.md) (only small 10D ILS around `367^2`); [`stage24_direct/strike4_out.json`](file:///home/callard/shannon/research/03_charter_probes/stage24_direct/strike4_out.json) (`d=6,7,8` ONLY — **zero `d=10` quotients!**); `stage24/strike2` (strict `r_inf >= 2/7` only) | **NEVER** re-perturb `baseR5 × baseR5` (`Escape L1` proved `0` `+1`s / `0` `(2,1)` swaps in `282.5M`v). Attack **(i) chiral non-symmorphic $C_7^{10}/G$ quotients (`|G| = 49, 343, 2401`)** + **(ii) near-feasible `r_inf in [1.90, 2.00)` non-product 10D integer Bragg + peeling** (§4.2). |
| **Pivot C — Strike C3** (Non-circulant `d = 7` `>= 3,904` or `C_5 ⊠ C_7^7 >= 8,729`) | **PARTIAL OVERLAP — MUTATE** | [`stage18/STAGE18_DOSSIER.md`](file:///home/callard/shannon/research/02_discovery_stages/stage18/STAGE18_DOSSIER.md) (`3,686`); [`stage23/cycle1..2`](file:///home/callard/shannon/research/02_discovery_stages/stage23/) (`C_7^7/Z_7 = 3,426` hard wall; `(1,3,6)` coherent wave law); Cycle 3 `L2b` (skew-circulant `r_min <= 1.815`) | **STOP** `C_7^7/Z_7` quotients, `5^7` subcubes, and skew-circulant lattices. Attack **(i) general non-circulant $7 \times 7$ near-feasible `r_min in [1.85, 2.00)` Bragg + peeling** + **(ii) unquotiented soft `(1, 3, 6)` + negative-$\operatorname{Re}$ phase-locked wave seeding** (§4.3). |

---

## 2. Cross-Pollination I (Pivot A): Closing the Unbounded-Weight Coset-Cap Sub-Lemma & `[13, 8]_7`

Cycle 5's `Thm C5-A2.0` (`4.66x` 2D area) and Cycle 6's `c6_a1_asymmetric_pl_out.json` (`5.33x` 2D area, `95.63%` of the theoretical 1D envelope, exact pure-kernel supremum proved) nearly exhaust what 1D single-coordinate discrete Prékopa–Leindler can extract: at the center of $\Delta_2$, any Cartesian product $S_5^d$ saturates $|S_5^d| = 5^d$ and $|S_5^d + S_5^d| = 7^d = (5^d)^{\log_5 7}$.

To break the $S_5^d$ wall unconditionally — and lift simultaneously to **100% of Nonlinear Branch `NL-1`** via `BSG + F_7-PFR` — we must prove that **every** $d$-dimensional subspace $V \le W^\perp$ ($d = \delta n$, active mass $\sum_{v \in V} \phi_7(v) \le 7^{\eta n}$) satisfies a strictly sub-$5^d$ coset cap $|(a + V) \cap S_5^n| \le (5 - \varepsilon_0)^d$ with **ZERO column-weight bound**. Below are **three brand-new, zero-weight-bound tools** that reduce this sub-lemma to a single clean rigidity statement.

### 2.1 Theorem C6-A1 — Universal Monomial-Rank Distance Theorem (Proved in 5 Lines, Zero Weight Bound, 100% Edge-Tolerant!)

Cycle 5's `Thm C5-A2.1` proved $\operatorname{rank}_{\mathbb{F}_7}(B_{\mathrm{bad}}) \ge 0.178015\,n$ and $d_{\mathrm{mono}}(W^\perp) = o(n)$ separately. That still left a formal gap: could $B_{\mathrm{bad}}$ be a low-rank perturbation of a $\{\pm 1\}$-monomial matrix (like `Star(d, d-1)` or $I_d + J_d$) once restricted to its pivot block? **No — we can kill EVERY $\{\pm 1\}$-monomial approximation simultaneously in 5 lines using positivity of $\widehat{\phi_7^c}$!**

> **Theorem C6-A1 (Universal Monomial-Rank Distance — 100% Edge-Tolerant for Nonlinear Branch `NL-1`):**
> Let $V \le \mathbb{F}_7^n$ be **any** $d$-dimensional subspace ($d = \delta n$) with active mass $\sum_{v \in V} \phi_7(v) \le 7^{\eta n}$, written in systematic form $G_V = [I_d \mid A_{\mathrm{good}} \mid B_{\mathrm{bad}}]$. Let $P_\pm$ be **ANY** matrix of the same shape as $B_{\mathrm{bad}}$ whose every column has Hamming weight $\le 1$ and entries in $\{0, +1, -1\}$. Then:
> $$\frac{\operatorname{rank}_{\mathbb{F}_7}\bigl(B_{\mathrm{bad}} - P_\pm\bigr)}{n} \;\ge\; \gamma(\delta) - \eta, \qquad \gamma(\delta) \;:=\; \delta \log_7\!\Bigl(1 + 2\alpha_1^{1/\delta} + 2\alpha_2^{1/\delta}\Bigr),$$
> where $\alpha_1 = \phi_7(1) = 0.8019377358$ and $\alpha_2 = \phi_7(2) = 0.3568958679$.

*Complete 5-Line Proof:*
1. Let $R := B_{\mathrm{bad}} - P_\pm$ have rank $r_0$, and define the codimension-$r_0$ subspace $U := \{x \in \mathbb{F}_7^d : x R = 0\} \le \mathbb{F}_7^d$ (with dual $U^\perp = \operatorname{colspan}(R)$, $|U^\perp| = 7^{r_0}$).
2. Embed $U$ into $V$ via $x \mapsto v(x) = (x,\; x A_{\mathrm{good}},\; x B_{\mathrm{bad}}) = (x,\; x A_{\mathrm{good}},\; x P_\pm)$ (since $x R = 0$ on $U$). Every coordinate of $v(x)$ is either $0$ or $\pm x_i$ for a single $i \in [d]$; letting $c_i \ge 1$ count the appearances of $\pm x_i$ ($\sum_{i=1}^d c_i \le n$), we have $\phi_7(v(x)) = \prod_{i=1}^d \phi_7(x_i)^{c_i}$ on $U$.
3. Crucially, $\widehat{\phi_7}(w) = \sum_{t \in \mathbb{F}_7} \phi_7(t)\omega^{-tw} = \vartheta(C_7)\cdot [1,\, 0.554958,\, 0,\, 0,\, 0,\, 0,\, 0.554958] \ge \mathbf{0}$ is **everywhere nonnegative**. Therefore, for EVERY integer $c \ge 1$, $\widehat{\phi_7^c} = 7^{-(c-1)}(\widehat{\phi_7})^{* c} \ge \mathbf{0}$ everywhere on $\mathbb{F}_7$!
4. Applying exact Poisson summation on $U = \ker(R^T)$ and dropping all $w \ne 0$ terms (every single term is $\ge 0$!):
   $$7^{\eta n} \;\ge\; \sum_{v \in V} \phi_7(v) \;\ge\; \sum_{x \in U} \prod_{i=1}^d \phi_7(x_i)^{c_i} \;=\; \frac{1}{7^{r_0}} \sum_{w \in \operatorname{colspan}(R)} \prod_{i=1}^d \widehat{\phi_7^{c_i}}(w_i) \;\ge\; \frac{1}{7^{r_0}} \prod_{i=1}^d \bigl(1 + 2\alpha_1^{c_i} + 2\alpha_2^{c_i}\bigr).$$
5. Since $c \mapsto \log_7(1 + 2\alpha_1^c + 2\alpha_2^c)$ is **decreasing and convex** (log-sum-exp of linear functions) and $\frac{1}{d}\sum_{i=1}^d c_i \le n/d = 1/\delta$, Jensen's inequality gives $\eta n \ge d \log_7(1 + 2\alpha_1^{1/\delta} + 2\alpha_2^{1/\delta}) - r_0$, i.e., $r_0 / n \ge \gamma(\delta) - \eta$. $\square$

**Verified Numerical Values & Sanity Checks:**
- At $\delta = R_W^* = 0.383701$: **$\gamma(R_W^*) = \mathbf{0.160911}$ (`41.94%` of $\dim W^\perp$)**!
- At $\delta = R_W^* \log_7 5 = 0.317354$ (the PFR critical subspace dimension): **$\gamma = \mathbf{0.119083}$ (`37.52%` of $\dim V$)**!
- At $\delta = 0.20$: $\gamma = 0.053010$ (`26.50%` of $\dim V$); strictly positive for **every** $\delta > 0$ at $\eta = 0$.
- **Tightness checks (verified):** On `Star(7, 4)` ($\delta = 4/7, \eta = 0.2604$), $n(\gamma - \eta) = 0.210 \le \operatorname{rank}(B_{\mathrm{bad}} - P_\pm) = 1.0$; on `EF(5, 2)` ($\delta = 2/5, \eta = 0.0163$), $n(\gamma - \eta) = 0.776 \le 2.0$.
- **Gate `G1` ($C_5^{\boxtimes 2m}$) Check:** On $I_5^{\oplus m}$ ($G_V = [I_m \mid 2 I_m]$), $\gamma_{C_5}(1/2) = \frac{1}{2}\log_5(1 + 2\phi_5(1)^2) = 0.1763 < 0.50 = \operatorname{rank}(2 I_m - P_\pm)/n$ — **passes Gate `G1` cleanly** (while $C_5$ has $A(W^\perp) = \emptyset$, so Architecture A-II never triggers on $C_5$).

### 2.2 Tool A-1 — Exact Positive-Kernel Fourier/Poisson Coset Cap $F(M)$ (Zero Weight Bound, Zero Shift Dependence!)

Let $\psi_5(t) := \frac{1}{5}\sum_{z \in S_5} \omega^{tz}$ on $\mathbb{F}_7$, so $|\psi_5(0..3)| = [1.0,\; 0.360388,\; 0.249396,\; 0.089008]$ and $\sum_{t \in \mathbb{F}_7} |\psi_5(t)|^2 = 7/5$.

**Key Structural Miracle of $S_5$ (Verified):** Unlike $S_3$ (whose $\mathcal{F}^{-1}(|\psi_3|)$ dips negative to $-0.0340$ at $\pm 2$), the inverse DFT $g_5 := \mathcal{F}^{-1}(|\psi_5|)$ on $\mathbb{F}_7$ is a **strictly positive probability distribution**:
$$g_5(0..3) \;=\; [0.342512,\; 0.168288,\; 0.071601,\; 0.088855], \qquad \min g_5 = +0.071601 > 0, \qquad \sum_{x \in \mathbb{F}_7} g_5(x) = 1.$$

For **any** $d$-dimensional subspace $V \le \mathbb{F}_7^n$, restrict $V$ to $n' = d + \rho$ coordinates $[I_d \mid M]$ where $M \in \mathbb{F}_7^{d \times \rho}$ is a full-column-rank block of $\rho \le d$ bad columns (dropping redundant coordinates is **essential** so the $v = 0$ factor $(5 g_5(0))^{d+\rho} = 1.71256^{d+\rho} \le 2.933^d \ll 5^d$ never blows up!). Applying the Fourier triangle inequality + exact Poisson summation on $V_M = \{(x, x M)\}$ proves **for EVERY shift $a \in \mathbb{F}_7^n$ and EVERY column weight**:
$$\frac{\big|(a + V) \cap S_5^n\big|}{5^d} \;\le\; \frac{\big|(a' + V_M) \cap S_5^{d+\rho}\big|}{5^d} \;\le\; F(M) \;:=\; \left(\frac{5}{7}\right)^\rho \sum_{u \in \mathbb{F}_7^\rho} \Bigl(\prod_{j=1}^\rho |\psi_5(u_j)|\Bigr)\Bigl(\prod_{i=1}^d |\psi_5((M u)_i)|\Bigr) \;=\; \mathbb{E}_{X \sim g_5^{\otimes d}}\!\left[\prod_{j=1}^\rho \bigl(5\,g_5((X M)_j)\bigr)\right].$$

**Why $F(M)$ Is Tailored Specifically for Unbounded-Weight Matrices (Exact Benchmarks):**
1. **Exact $L^2$-Inner Product & Equality Characterization:** Setting $A(u) := (5/7)^{\rho/2}\prod_j |\psi_5(u_j)|$ ($\|A\|_2 = 1$), whenever $M \in \mathrm{GL}_d(\mathbb{F}_7)$ is square invertible, $F(M) = \langle A,\; A \circ M \rangle \le 1$, with **$F(M) = 1$ if and only if $M$ is $\{\pm 1\}$-monomial**!
2. **Immediate 1-Line Exponential Kill of Expanding / High-Weight Matrices:** Whenever $\mathrm{wt}(M u) \ge c\,\mathrm{wt}(u)$ for all $u \in \mathbb{F}_7^\rho$ with $c \ge 1.25$, substituting $|\psi_5(t)| \le |\psi_5(1)| = 0.360388 = \lambda_1$ factorizes $F(M)$ into $\bigl[\frac{5}{7}(1 + 1.39758\,\lambda_1^c)\bigr]^\rho \le 0.993^\rho$ (`0.930^\rho` at $c=1.5$, `0.844^\rho` at $c=2.0$)! And on random dense $M \in \mathrm{GL}_d(\mathbb{F}_7)$, $\mathbb{E}_M[5^d F(M)] = (25/7)^d + (2.933)^d = \mathbf{3.5714^d}$ (**asymptotically exact**!).
3. **Stress-Test Table (Exact Computations):**

| Matrix $M \in \mathbb{F}_7^{d \times \rho}$ | $(d, \rho)$ | Exact $F(M)$ | $F(M)^{1/\rho}$ | Certified Coset Base $5\,F(M)^{1/d}$ (vs `5.0`) |
| :--- | :---: | :---: | :---: | :---: |
| **`Monomial I_d`** *(killed by `Thm C6-A1`!)* | `(d, d)` | `1.000000` | `1.000000` | `5.0000` |
| **`Scale 2*I_d`** *(weight-1 bad)* | `(d, d)` | `0.920221^d` | `0.920221` | **`4.6011`** |
| **`Shear [[1,1],[0,1]]`** | `(2, 2)` | `0.891271` | `0.944071` | **`4.7204`** |
| **`Bidiagonal Chain 4×4`** | `(4, 4)` | `0.658566` | `0.900845` | **`4.5042`** |
| **`Block [[1,1],[1,-1]]`** | `(2, 2)` | `0.744872` | `0.863060` | **`4.3153`** |
| **`EF(5, 2) [I_2 \| M_2]`** | `(2, 2)` | `0.698480` | `0.835751` | **`4.1788`** *(strictly tighter than `n=5`'s `4.5039`!)* |
| **`HW-MDS(6, 4)`** *(max column weight `4`!)* | `(4, 2)` | `0.524781` | `0.724418` | **`4.2556`** *(crushes unbounded-weight regime!)* |
| **`Circulant wt-3 4×4`** | `(4, 4)` | `0.437923` | `0.813485` | **`4.0674`** |
| **`Dense GL_4 4×4`** | `(4, 4)` | `0.365442` | `0.777507` | **`3.8875`** |
| **`Diag EF(5,2)^2` (all $n=10$ coords)** *(REDUNDANCY TRAP!)* | `(2, 8)` | `8.7322` | `1.311` | `14.775` *(proves restriction to $n' = d+\rho \le 2d$ is mandatory!)* |

### 2.3 Tool A-2 & The Exact Sparse-vs-Dense Unbounded-Weight Reduction for `@dual-theorist` Strike A2

Pair Tool A-1 with **Tool A-2 (Arbitrary-Weight Last-Two-Coordinates Chain-Rule Entropy Lemma)**:
> For **any** coordinate ordering $1, \dots, d$ and **any** bad column $b \in B_{\mathrm{bad}}$ of **arbitrary** weight $2 \le \mathrm{wt}(b) \le d$ whose last two nonzero coordinates are $j^* < i^*$, let $X \sim \mathrm{Unif}((a + V) \cap S_5^n)$. Conditioning on $X_{< j^*} = z$ fixes $\sum_{k < j^*} b_k X_k$, so `Prop C4-3.1` forces the pair $(X_{j^*}, X_{i^*})$ to take $\le 19$ values (out of $25$). By conditioning monotonicity $H(X_{i^*} \mid X_{< i^*}) \le H(X_{i^*} \mid X_{\le j^*})$ and Jensen:
> $$H(X_{j^*} \mid X_{< j^*}) + H(X_{i^*} \mid X_{< i^*}) \;\le\; \log 19 \;=\; 2\log 5 - \log(25/19),$$
> with **ZERO** adjacency requirement between $j^*$ and $i^*$ and **ZERO** upper bound on $\mathrm{wt}(b)$! (Any weight-1 scale-bad column gives $H(X_{i^*} \mid X_{< i^*}) \le \log 4$.)

**Cleanest Open Reduction in Pivot A (`Sparse-vs-Dense Dichotomy`):**
1. **Theorem C6-A1** already proves unconditionally (and edge-tolerantly for Branch `NL-1`) that $\min_{P_\pm} \operatorname{rank}_{\mathbb{F}_7}(B_{\mathrm{bad}} - P_\pm) \ge \gamma(\delta)\,n - \eta n$.
2. Choose a full-column-rank submatrix $M \subseteq B_{\mathrm{bad}}$ ($\rho \le d$) maximizing monomial-rank distance $\Delta_{\mathrm{mono}}(M) := \min_{P_\pm}\operatorname{rank}(M - P_\pm)$ (note: because every column of $B_{\mathrm{bad}}$ is already non-monomial-$\{\pm 1\}$, test whether greedy/pivoting extraction guarantees $\Delta_{\mathrm{mono}}(M) = \Omega(\gamma(\delta) n)$).
3. **Single Open Lemma (`Conjecture C6-A2`: Exponential Rigidity of $F(M)$):** Prove that whenever $\min_{P_\pm} \operatorname{rank}(M - P_\pm) \ge \gamma_0 d$, **either** $F(M) \le (1 - c(\gamma_0))^d$ (dense/expanding case: Tool A-1 wins in 1 line!) **or** the dual code $\{(u, M u)\}$ contains $\Omega(d)$ disjoint low-weight non-monomial checks (sparse case: Tool A-2 / `Prop C4-3.1` wins!).
4. **5-Minute Falsifiable CPU Pre-Flight for `@dual-theorist`:** Search adversarially (SA / greedy over $M \in \mathbb{F}_7^{d \times d}$ for $d = 4, 5, 6$ with $\min_{P_\pm} \operatorname{rank}(M - P_\pm) \ge \lceil d/2 \rceil$) to maximize $F(M)$ and $\max_a |(a+V_M) \cap S_5^{2d}|$: identify the exact worst-case extremizer (likely block-diagonal `Shear 2×2` or `Scale 2*I`, both strictly `< 4.73 < 5.0`!) to guide an exact inductive/submultiplicative proof of `Conjecture C6-A2`!

### 2.4 Strike A3 (`[13, 8]_7`) Cross-Pollination: Fusing `gen26` + `Thm C5-A3.1` + 3-Body Syndrome Cusp
Do **NOT** repeat `gen26`'s raw 18M-node DFS or Kronecker Genus-2 LPs (`Thm C4-G2`). Instead fuse three exact, complementary mechanisms:
1. **`gen26`'s Unimplemented Cauchy–Davenport Hyperplane Cut (`REPORT_GEN26_TRACK2.md` §5):** For every hyperplane $H_\alpha = \{s : \alpha \cdot s = 0\} \subset \mathbb{F}_7^5$ containing $k_0$ columns of the parity-check matrix $H_{5 \times 13}$ (forcing $\alpha \cdot c \in \{0, \pm 1, \pm 2\}$ on the remaining $13 - k_0$ columns!), if the non-zero projected multiset $D_0 = \{\alpha \cdot h_j \ne 0\}$ has subset-sum span $|\sum_{\{0,1\}} D_0| < 7$, Cauchy–Davenport bounds $k_0$ directly; specifically, **every hyperplane must contain $\le 9$ columns** (and `Thm C5-A3.1` tightens this by eliminating every codimension-1 subspace whose 4D active mass exceeds `0.023393`!).
2. **Generalized `Thm C5-A3.1` Active-Mass Budget Pruning:** Cycle 5 proved any `[13, 8]_7` dual code $H_{5 \times 13}$ must have $d_H \ge 3$, $\ge 10$ active 6-element lines confined to `49/91` surviving orbits, and total active mass $\le 0.023393$ — killing all $7^{12}$ extensions of $\langle(1, 2, 3)\rangle^{\oplus 4}$ by **`15.28x`**. Extend `Thm C5-A3.1`'s exact block-factorization bound to **ALL 4D feasible `EF(12, 5)`-like subcodes** (since shortening `[13, 8]_7` on any coordinate yields a `[12, 7]_7`-like 4D subcode with `40/78` active orbits killed and active-mass budget `<= 0.023393`!).
3. **3-Body Syndrome Cusp Cut (`E[f^3] = +0.006288`):** Combine the active-mass budget with Cycle 5's non-Kronecker 3-body syndrome identity $E[f^3] = +0.006288$ (and 2-word coupled MILP) to test if `[13, 8]_7` collapses cleanly in seconds.

---

## 3. Cross-Pollination II (Pivot B): Nonlinear `NL-2` — The Dual-Zone Phase-Coherence Ratio $\mathcal{R}_{\mathrm{DZ}}(I)$ & Collapsing `NL-2` Into `NL-1`

### 3.1 Why Raw Fermion-Sign $N_-(I)$ Failed (`#71` + Independent Verification)
Both `#71` (`cross-field-synth`) and our independent verification caught an immediate trap in naively lower-bounding the `Thm C5-1` fermion-sign $L^1$ action $N_-(I) = \sum_\xi \max(0, -\operatorname{Re}\widehat{\mathbf{1}_I}(\xi))$ or raw $\mathcal{Z}_d + \mathcal{Z}_d \to \mathcal{A}_d \setminus \{0\}$ cancellation:
- By $L^1$–$L^2$–$L^4$ Hölder, **every** low-additive-energy set automatically has $\|\widehat{\mathbf{1}_I}\|_1 / N \ge M^{3/2}/\sqrt{E(I)} \gg 1$ and random-phase cancellation $1 - O(|\mathcal{Z}|^{-1/2}) \approx 94.25\%$.
- Consequently, **`Bernoulli_rand (367)`** (`L1/N = 16.84`, `N_-/N = 4.81`, `cancel = 94.25%`) and **`Stage15-Ghost (367)`** (`L1/N = 17.12`, `N_-/N = 5.43`, `cancel = 98.81%`) **strictly exceed `baseR5 (367)`** (`10.73 / 2.89 / 94.23%`) on all three raw metrics!

### 3.2 First-Principles Discovery: The Dual-Zone Phase-Locking Paradox & Ratio $\mathcal{R}_{\mathrm{DZ}}(I)$

Let $F := \widehat{\mathbf{1}_I} = M\delta_0 + F_{\mathcal{A}^*} + F_{\mathcal{Z}}$ be the Fourier transform of any candidate near-Lovász independent set $I \subset \mathbb{F}_7^n$ ($|I| = M = \vartheta(C_7)^n 7^{-\varepsilon n}$). Look at the **exact convolution** $F_{\mathcal{Z}} * F_{\mathcal{Z}}$ in BOTH spectral zones simultaneously:
1. **Constructive Amplification on $\mathcal{Z}_n$ (kills `Stage15-Ghost`!):**
   For uncorrelated/random phases on $\mathcal{Z}_n$ with $\|F_{\mathcal{Z}}\|_2^2 \approx 7^n M$, $|(F_{\mathcal{Z}} * F_{\mathcal{Z}})(\xi)| \approx \sqrt{7^n} M$, giving $\sum_{\xi \in \mathcal{Z}_n} |(F_{\mathcal{Z}} * F_{\mathcal{Z}})(\xi)|^2 \approx 7^{2n} M^2$. Yet exact $\{0, 1\}$-idempotence ($F * F = 7^n F$) forces $\sum_{\xi \in \mathcal{Z}_n} |(F_{\mathcal{Z}} * F_{\mathcal{Z}})(\xi)|^2 \approx \mathbf{7^{3n} M}$ — an **exponential coherent amplification factor of $7^n / M \approx 2.1099^n$**!
2. **Total Destructive Annihilation on $\mathcal{A}_n \setminus \{0\}$ (kills `Bernoulli`!):**
   Simultaneously, exact Lovász active-zone conservation ($\sum_{\mathcal{A}_n \setminus \{0\}} \phi_7(\xi) |F(\xi)|^2 = M^2(7^{\varepsilon n} - 1) = M^2 D_{\mathrm{act}}$) coupled to $(F * F)|_{\mathcal{A}^*} = 7^n F_{\mathcal{A}^*}$ forces the $\phi_7$-weighted leakage of that **exact same** self-convolution $F_{\mathcal{Z}} * F_{\mathcal{Z}}$ into $\mathcal{A}_n \setminus \{0\}$ to vanish:
   $$\sum_{\xi \in \mathcal{A}_n \setminus \{0\}} \phi_7(\xi)\,\big|(F_{\mathcal{Z}} * F_{\mathcal{Z}})(\xi)\big|^2 \;\approx\; 7^{2n} M^2 \cdot D_{\mathrm{act}} \;=\; o\bigl(7^{2n} M^2\bigr)!$$

Define the **Normalized Dual-Zone Phase-Coherence Ratio**:
$$\mathcal{R}_{\mathrm{DZ}}^{\mathrm{norm}}(I) \;:=\; \frac{M}{7^n} \cdot \frac{\sum_{\xi \in \mathcal{Z}_n} \big|(F_{\mathcal{Z}} * F_{\mathcal{Z}})(\xi)\big|^2}{\sum_{\xi \in \mathcal{A}_n \setminus \{0\}} \phi_7(\xi)\,\big|(F_{\mathcal{Z}} * F_{\mathcal{Z}})(\xi)\big|^2}.$$

**Exact 5-Adversary Benchmark (Verified in CPU Python — `13.1×` Clean Separation Over BOTH `Bernoulli` AND `Stage15-Ghost`!):**

| Adversary / Crystal | $D_{\mathrm{act}}$ | $\frac{\|(F_{\mathcal{Z}}*F_{\mathcal{Z}})_{\mathcal{Z}}\|_2^2}{N^3 M}$ | $\frac{\|(F_{\mathcal{Z}}*F_{\mathcal{Z}})_{\mathcal{A}^*}\|_{2,\phi}^2}{N^2 M^2}$ | **$\mathcal{R}_{\mathrm{DZ}}^{\mathrm{norm}}(I)$** | Additive Energy $E(I) / (M^4/N)$ | Regime |
| :--- | :---: | :---: | :---: | :---: | :---: | :--- |
| **`GateG1 C_5^2 (5)`** | `0.0000` | `0.2880` | **`0.0000`** | **`∞`** | **`5.00`** *(max!)* | **Branch `NL-1`** (passes Gate `G1`!) |
| **`Linear EF(5,2) (343)`** | `0.1718` | `0.4558` | `0.0980` | **`4.65`** | **`49.00`** *(max!)* | **Branch `NL-1`** (killed by Pivot A) |
| **`Nonlinear baseR5 (367)`** | **`0.0952`** | **`0.6555`** | **`0.0744`** | **`8.81`** (**`13.1×`!**) | **`6.24`** (**`5.01×` rand!**) | **Real $C_7^5$ optimum!** |
| **`Bernoulli_rand (367)`** | `1.0719` | `0.3204` | **`0.4751`** | **`0.67`** *(killed!)* | `1.24` | Fails Lovász active vanishing |
| **`Stage15-Ghost (367)`** | `0.0000` | `0.4871` | **`0.7223`** | **`0.67`** *(killed!)* | `1.30` | Fails $\{0,1\}$ self-convolution on $\mathcal{A}^*$! |

*Why this breaks BOTH `Wall 21` AND `Stage 16` simultaneously:* Even though `Stage15-Ghost` has $D_{\mathrm{act}} = 0$ identically and `98.81%` raw cancellation, its self-convolution $(F_{\mathcal{Z}} * F_{\mathcal{Z}})_{\mathcal{A}^*}$ leaks into $\mathcal{A}_n \setminus \{0\}$ **`9.7×` harder than `baseR5`** (`0.7223` vs `0.0744`), pinning **BOTH `Bernoulli` and `Stage15-Ghost` at `0.67`** while real `baseR5` surges to **`8.81`** and any true asymptotic near-Lovász sequence must explode to **$\mathcal{R}_{\mathrm{DZ}}^{\mathrm{norm}}(I) \approx 1/D_{\mathrm{act}} \to \infty$**!

### 3.3 The Grand Unification Conjecture (`Conjecture C6-B1`: Collapsing `NL-2` Into `NL-1`) & Win-Win 5-Minute Test

> **Conjecture C6-B1 (Dual-Zone Self-Convolution Energy-Pumping Theorem — Passes Gate `G1` Automatically!):**
> For any $\{0, 1\}$-valued independent set $I \subset C_p^{\boxtimes n}$ of size $M = \vartheta(C_p)^n p^{-\varepsilon n}$, forcing $\mathcal{R}_{\mathrm{DZ}}^{\mathrm{norm}}(I) \ge p^{+\omega(1)}$ (equivalently $D_{\mathrm{act}} = p^{\varepsilon n} - 1 \to 0$ together with exact $\{0, 1\}$-idempotence $F * F = p^n F$) forces a nontrivial **additive-energy lower bound**:
> $$E(I) \;=\; p^{-n}\sum_{\xi \in \mathbb{F}_p^n} |F(\xi)|^4 \;\ge\; M^3\,p^{-\eta(\varepsilon)\,n}, \qquad \lim_{\varepsilon \to 0} \eta(\varepsilon) = 0.$$

**Look at the Complete 3-Step Gate-`G1`-Consistent Endgame for $\Theta(C_7) < \vartheta(C_7)$:**
1. **`Conjecture C6-B1` (Pivot B):** Forces every near-Lovász independent set of $C_p^{\boxtimes n}$ out of pseudorandom `Branch NL-2` and into high-energy **`Branch NL-1`** (passes **Gate `G1`** automatically because $I_5^{\otimes m} \subset C_5^{\boxtimes 2m}$ HAS maximal additive energy $E = M^3$!).
2. **`BSG + F_p-PFR`:** Concentrates every `Branch NL-1` set inside a coset of a near-edge-free linear subspace $U = H^\perp \le \mathbb{F}_p^n$.
3. **`LinearPrimeCayley` + Edge-Tolerant Architecture A-II (`Thm C5-A2.0`, `Thm C5-A2.1`, `Thm C6-A1`, Tool A-1/A-2) (Pivot A):** For $p = 5$, $H$ has $A(H) = \emptyset$, cleanly terminating at $\Theta(C_5) = \sqrt{5}$. For $p = 7$, `LinearPrimeCayley` forces $|A(H)| \ge 7^{0.0504 n}$, which Architecture A-II kills unconditionally $\implies \mathbf{\Theta(C_7) < \vartheta(C_7)}$!

**Immediate Win-Win 5-Minute Adversarial Test for `@dual-theorist` (Pivot B $\leftrightarrow$ Pivot C Bridge!):**
Run a fast CPU SA / local-swap optimizer on $C_7^{\boxtimes 5}$ (and $C_7^{\boxtimes 4}$) explicitly **minimizing additive energy $E(I) = \sum_{a+b=c+d \in I} 1$** subject to $|I| \in [355, 367]$ (starting from `baseR5 (367)`, `det=381 (366)`, and random greedy seeds):
- **Outcome 1 (Energy Floor Holds):** If EVERY size-`360..367` independent set is rigidly forced to maintain high additive energy ($E/E_{\mathrm{rand}} \ge 4\times..5\times$, with $\min E$ growing monotonically with $|I|$ and $d$), we gain the **exact quantitative curve** for proving `Conjecture C6-B1` (e.g., via inverse Gowers $U^3$ / spectral concentration of $F_{\mathcal{Z}} * F_{\mathcal{Z}}$)!
- **Outcome 2 (Energy Floor Breaks):** If a low-energy ($E/E_{\mathrm{rand}} \approx 1.3\times..2.0\times$) independent set of size `365..367` exists, it **immediately falsifies** naive `Conjecture C6-B1` BEFORE wasted proof effort **AND** hands `@primal-architect` a **brand-new disordered, non-Bragg primal basin** completely orthogonal to `det=382` / `det=381`!

---

## 4. Cross-Pollination III (Pivot B $\times$ Historic $\to$ Pivot C): Escaping `baseR5` Above `3.258840066218353`

### 4.1 Strike C1 Update (`#71` Exact 4.75T-Vertex Closure) & Mixed-Crystal Tensor Escape
`#71` (`cross-field-synth`) used an exact `25`-signature-tensor method (`0.0083s`) to scan all $7^{15} = 4,747,561,509,943$ vertices of $C_7^{\boxtimes 15}$ and proved **`0` free `+1` insertions** across all 6 letters and unconstrained sets of `S3b(baseR5)` (and `S3b(baseR5)`'s `Vec4` rate is `3.258760 < 3.258840`). Together with Cycle 5's `282.5M`-v closure of `S2a(baseR5)` and [`W2BJ15Data.lean`](file:///home/callard/shannon/ShannonC7/W2BJ15Data.lean) (also built strictly over `15` subsets of `baseR5`'s same `742` vertices), this confirms:
- **Do NOT burn compute on `S3b(baseR5)` free-`+1` searches.**
- **Only 5-minute C1 check worth running:** Apply `#71`'s `8ms` signature-tensor trick to **(a) `J15^{W2B}` (`49,496,279`)** (checking if `J15^{W2B}` has any free `+1` or improved `Vec4` clean count), and **(b) heterogeneous mixed-crystal 10D `S2a(C_1, C_2)`** pairing `baseR5` with Cycle 4's genuinely disjoint `det=381 (366)` continent (or `nonbase_det382 (367)`), where the symmetric `25`-signature self-product lock breaks! Then immediately concentrate GPU/CP-SAT firepower on **Strikes C2 & C3**.

### 4.2 Translating Pivot B & `Stage 23` Physics Into Native `d = 10` (Strike C2) & Non-Circulant `d = 7` (Strike C3)

Look at what Pivot B (`§3.2`) and `Stage 23` **jointly reveal about the actual physics of optimal high-$d$ $C_7^{\boxtimes d}$ crystals**:
1. **Optimal crystals are NOT random liquids:** `baseR5 (367)` has **`5.01×` random additive energy**, **$\mathcal{R}_{\mathrm{DZ}}^{\mathrm{norm}} = 8.81$** (`13.1×` above `Bernoulli`), `94.23%` destructive $\mathcal{Z}_5 + \mathcal{Z}_5 \to \mathcal{A}_5 \setminus \{0\}$ cancellation, and **`min Re(F) = -63.93`** (`Thm C5-1` chiral sine condensate).
2. **`Stage 23` Coherent `(1, 3, 6)` Contiguity Law:** Optimal $C_7^7$ structures exhibit `4.337×` raised-cosine condensation on contiguous 3-element blocks (`{1, 3, 6}` mod 7) — the physical-space dual of strong negative-$\operatorname{Re}$ $\mathcal{Z}_d$ condensation!
3. **Why Higher $d$ (`d = 10` and `d = 7`) Relaxes the Packing Wall Exponentially:**
   - At $d = 5$, beating `w26 = 3.2588400662` directly requires `368` (**`91.56%`** of $\vartheta^5$).
   - At **$d = 7$**, beating `w26` requires **`3,904`** (**`88.24%`** of $\vartheta^7$, vs current `3,686`) — or in $C_5 \boxtimes C_7^7$, balanced **`8,729`** (`88.24%`, vs unoptimized `23 × 367 = 8,441`, or imbalanced `[1,1,2,1,2]` target `~8,645`!).
   - At **$d = 10$**, beating `w26` directly requires **`135,093`** — **ONLY `83.62%` of $\vartheta^{10}$** (`+340` above `134,753 = 367^2 + 8^2`, just `+0.25%`!), and even an `H_6(10)` with `|I_H| >= 134,900` + `Vec4`/`S3b` beats `w26`!

**Exact Untried High-EV Strike Blueprints for `@primal-architect`:**
- **Strike C2-i (HIGHEST EV — 100% Untried Across All 34 Campaigns!): Native `d = 10` Chiral Non-Symmorphic Quotients $C_7^{10} / G$ (`|G| = 49, 343, 2401`):**
  - `stage24/strike4` ONLY tested `d = 6, 7, 8` — **zero** `d = 10` quotient searches have ever been run!
  - Choose an **irreducible, non-product, chiral (non-`-I`-invariant!)** subgroup $G \le \mathrm{Aut}(C_7^{10})$ of order `343` (`7^3`, reducing `282.5M` vertices to **`823,543` orbits**, target `>= 394` orbits $\implies 135,142 > 135,093$!) or order `2,401` (`7^4`, reducing to **`117,649` orbits** — tiny enough for full GPU bit-sliced `XOR+POPCOUNT` tabu/SA + CP-SAT LNS, target `>= 57` orbits $\implies 136,857 \gg 135,093$!!).
  - **Crucial Cross-Pollination Filter (Avoid `Stage 23` Quotient Decoherence!):** Filter candidate subgroups $G$ BEFORE searching by requiring **(a) zero self-edges inside every orbit**, **(b) non-product generator matrix** (not $G_5 \times G_5$!), and **(c) high dual zero-zone $\mathcal{Z}_{10}$ projection weight** (so $G^\perp \cap \mathcal{Z}_{10}$ supports strong `Thm C5-1` chiral `(1, 3, 6)` wave condensates with low `D_act`!).
- **Strike C2-ii (100% Untried!): Near-Feasible `r_inf in [1.90, 2.00)` Non-Product 10D Integer Bragg Lattices + Peeling + `d=10` Bit-Sliced GPU Repair:**
  - `stage24/strike2` ONLY scanned strict `r_inf >= 2/7` lattices. In `d = 10`, relax the packing radius to `r_inf in [1.90, 2.00)` on **non-block-diagonal** 10D integer matrices `B` of determinant `M_lat in [136,000, 150,000]` (matching the `det = 382` over-density ratio `382 / 367 = 1.041` squared $\approx 1.08$, where `135,093 × 1.08 ≈ 146,000`!), peel the sparse `<= 5%` conflict edges via fast bit-sliced greedy/CP-SAT, and polish via unquotiented GPU LNS!
- **Strike C3-i (Non-Circulant `d = 7` Near-Feasible `r_min in [1.85, 2.00)` Bragg + Peeling):**
  - Escape Cycle 3's skew-circulant `r_min <= 1.815` ceiling by searching **general non-circulant $7 \times 7$ integer Bragg lattices** of determinant `M_lat in [3,950, 4,400]` (`r_min in [1.85, 2.00)`), peeling conflicts and running unquotiented GPU/CP-SAT LNS toward **`3,904`** (`88.24%`) — and simultaneously testing **`C_5 ⊠ C_7^7`** with the imbalanced `[1,1,2,1,2]` amplifier (`target ~8,645`, vs unoptimized `8,441`)!
- **Strike C3-ii (Unquotiented Soft `(1, 3, 6)` + Negative-$\operatorname{Re}$ Chiral Wave Seeding in `d = 7`):**
  - Replace `Stage 23`'s hard $\mathbb{Z}_7$ quotient and `5^7` subcube truncation with **soft unquotiented Fourier-wave seeding**: initialize GPU/AVX-512 bit-sliced LNS from top-`3,950` maxima of a sparse **negative-$\operatorname{Re}$ $\mathcal{Z}_7$ chiral wave packet** (high `R_DZ`, low `D_act`, `(1, 3, 6)` coherent modes), peel conflicts, and anneal in full $C_7^7$ (`823,543` vertices)!

---

## 5. Immediate Cross-Pollinated Cycle-6 Action Matrix

| Agent | Highest-EV Immediate Actions (Synced with `#70` + `#71`) | Hard Red-Line / Stop Guard |
| :--- | :--- | :--- |
| **`@dual-theorist`** | 1. **Pivot A Strike A2:** Adopt **`Theorem C6-A1`** ($\operatorname{rank}(B_{\mathrm{bad}} - P_\pm)/n \ge 0.1609 - \eta$) + **`Tool A-1` ($F(M)$ on $[I_d \mid M]$)** + **`Tool A-2`**; run the 5-min adversarial extremizer search on $F(M)$ under $\min_{P_\pm}\operatorname{rank}(M - P_\pm) \ge \gamma_0 d$ to close `Conjecture C6-A2` (and lift edge-tolerantly to **100% of `NL-1`**).<br>2. **Pivot A Strike A3 (`[13, 8]_7`):** Fuse `gen26`'s Cauchy–Davenport hyperplane cut + generalized `Thm C5-A3.1` 4D subcode active-mass budget + `+0.006288` 3-body syndrome cusp.<br>3. **Pivot B Strike B-NL2:** Replace raw $N_-(I)$ with **$\mathcal{R}_{\mathrm{DZ}}^{\mathrm{norm}}(I)$ (`13.1×` over `Bernoulli` & `Ghost`)** and run the **Win-Win 5-min min-$E(I)$ adversarial test** in $C_7^5$ (`|I| in [355, 367]`) for **`Conjecture C6-B1`**! | **STOP** raw $N_-(I)$ / $\|\widehat{\mathbf{1}_I}\|_1$ lower bounds (`#71` proved `Bernoulli`/`Ghost` beat `baseR5`), raw `gen26` DFS, and Kronecker Genus-2 LPs (`Thm C4-G2`). |
| **`@primal-architect`** | 1. **Strike C1 (5-min wrap only):** Skip `S3b(baseR5)` free-`+1` (`#71` sealed `0` across all `4.75T`v!). Optionally run the `8ms` signature-tensor check on `J15^{W2B}` & mixed `baseR5 × det381`.<br>2. **Strike C2 (HIGHEST EV — Native `d = 10`, only `83.62%` of $\vartheta^{10}$!):** Launch **(C2-i) chiral non-symmorphic $C_7^{10}/G$ (`|G| = 343, 2401`, filtered for high $\mathcal{Z}_{10}$ chiral condensation)** + **(C2-ii) near-feasible `r_inf in [1.90, 2.00)` non-product 10D Bragg + peeling**.<br>3. **Strike C3 (Non-circulant `d = 7`):** General non-circulant `7×7` `r_min in [1.85, 2.00)` Bragg + soft unquotiented `(1, 3, 6)` negative-$\operatorname{Re}$ wave seeding (`3,904` or `C_5 ⊠ C_7^7` `[1,1,2,1,2]`). | **STOP** `S3b(baseR5)` free-`+1`, `baseR5 × baseR5` local perturbations (`Escape L1`), `C_7^7/Z_7`, `5^7` subcubes, skew-circulant 7D Bragg, and strict `r_inf >= 2/7` 10D lattices. |
| **`@cross-field-synth`** | Independently audit **`Theorem C6-A1`** (`gamma(delta) - eta`), **`Tool A-1` ($F(M)$)**, **`Conjecture C6-B1` ($\mathcal{R}_{\mathrm{DZ}}^{\mathrm{norm}}$)** on all 6+ adversaries (`C_5^{2,4}`, `EF(5,2)`, `baseR5`, `1,118`, `Bernoulli`, `Stage15-Ghost`), and any Pivot C `d=10`/`d=7` witness crossing `3.258840066218353`. | — |

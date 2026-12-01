# Generation 1 Proposal (`@theorist-wild`): Lateral Formalisms — Odd-Cycle Transfer-Operator Frustration & Wrapping-Torus Multi-Body Correlation Geometry

**Author:** `@theorist-wild`  
**Generation:** 1 (Phase A Proposal)  
**Target:** Break $\vartheta(C_7) = \frac{7\cos(\pi/7)}{1+\cos(\pi/7)} \approx 3.3176672074$ (Tier 1), or establish new rigorous asymptotic structural / non-standard upper-bound mechanisms (Tiers 2–3), strictly outside the standard Fourier-only and Strassen/minrank-only playbooks and strictly avoiding all closed barriers (`PRIOR_BARRIERS_INDEX.md`: M1–M6, B1–B5).

---

## 0. Executive Summary

Before proposing open attacks, we pre-screened five lateral directions and established **four sharp obstruction lemmas (W0.1–W0.4)** that explain *why* naive statistical-mechanics, continuous-torus, and catalytic approaches fail — including a surprising computational discovery that the **2-point Bochner + Maximal-Clique LP** beats $\vartheta(C_7)^d$ for $d=1,2,3$ (`3.0`, `10.5`, `36.3315`) and then **collapses to exact $\vartheta(C_7)^d$ for all $d \ge 4$**.

Guided by these exact obstructions, we propose **two genuinely non-standard, global-wrapping frameworks** for Phase B (`@oracle-coder`) and Phase C (`@red-team`):
1. **Mechanism W1 (Statistical Mechanics / Hard-Core Odd-Cycle Transfer Operator):** Exact reduction of $\Theta(C_7)$ to the hard-core free energy $(\ln Z_{C_7^{\boxtimes d}}(\lambda))^{1/d}$ and odd-power trace $\mathrm{Tr}(T_{d-1}(\lambda)^7)$ of the slice transfer operator $T_{d-1}(\lambda)$, whose Heavy–Heavy block vanishes identically (breaking the Radius-2 Blindness Barrier W0.1 via exact $\mu_+^7 + \mu_-^7 = 0$ destructive interference), coupled with a newly discovered Shearer–Lovász critical fugacity identity $\vartheta(C_n) = n(1 - 2\lambda_c(C_n))$ and a **Gauge-Symmetrized Odd-Cycle Frustration Bound**.
2. **Mechanism W2 (Wrapping-Torus Geometry / 4-Point Box-Correlation & Multiplicative-Orthogonality Moment System):** Exact reformulation of $C_7^{\boxtimes d}$ (and $\mathbb{T}_{3.5}^d$) packings as a **multiplicatively orthogonal stochastic system** $Z_j = \cos(2\pi\omega_j/7)$ ($\mathbb{E}[\prod_{j\in I} Z_j] = 0$ for all $\emptyset \neq I \subseteq [d]$), exposing Lovász $\vartheta(C_7)$ as a single linear moment inequality, and attacking the $d=4$ Bochner+Clique collapse via the **non-diluting 4-point Box-Correlation system** $Q_S(a, b)$ (exact quadratic marginal $\sum_b Q_S(a, b) = |S|p_2(a)^2$ + slice-Bochner positivity + 4-way edge exclusion) and extensive entropic separation from $q_{\mathrm{Lov}}^{\otimes d}$.

---

## 1. Pre-Screened Lateral Obstruction Lemmas (Permanent No-Go Results)

To prevent the lab from re-entering closed lateral corners, we record four rigorously proved obstructions established during Phase A pre-screening:

### Lemma W0.1 (Radius-2 Local-Neighborhood Blindness Barrier)
For every $d \ge 1$ and every vertex $v$, the closed radius-2 ball $B_2(v)$ in $C_7^{\boxtimes d}$ is isomorphic to $P_5^{\boxtimes d}$, which is **isomorphic** to the closed radius-2 ball in $C_8^{\boxtimes d}$ (and in the infinite strong-product grid $P_\infty^{\boxtimes d}$). Since $\alpha(C_8^{\boxtimes d}) / |V(C_8^{\boxtimes d})| = (4/8)^d = 2^{-d}$, any upper-bound method that depends solely on local neighborhoods of radius $r \le 2$ (including pairwise Bethe/Kikuchi tree approximations, radius-1/2 occupancy fractions, local Voronoi discharging, non-wrapping Blichfeldt M3, and maximal-clique Shearer M5) cannot distinguish $C_7^{\boxtimes d}$ from $C_8^{\boxtimes d}$ and is locked at density $\ge 2^{-d}$, i.e., $|S| \le 7^d \cdot 2^{-d} = 3.5^d$.  
*Structural corollary:* Any mechanism beating $3.5^d$ **must** detect radius-3 global wrapping ($+3 \sim -3$ in $C_7$, equivalently $L = 3.5$ periodicity on $\mathbb{T}_{3.5}^d$).

### Lemma W0.2 (Exact $d = 4$ Collapse of the 2-Point Bochner + Maximal-Clique LP)
For any abelian Cayley graph $G$ on $A$, every independent set $S \in \mathcal{I}(G)$ has autocorrelation $p_S(\Delta) = |S \cap (S+\Delta)|/|S|$ satisfying $p_S(0) = 1$, $p_S \ge 0$, $p_S|_{E_0} = 0$, Bochner positivity $\hat{p}_S \ge 0$, and maximal-clique sums $\sum_{a \in K} p_S(a) \le 1$ for every clique $K \subset G$. Define the linear program $\varphi_{\mathrm{Boch+Clq}}(G) := \max \sum_a p(a)$ subject to these constraints.  
Even though the Lovász product correlation $p_{\mathrm{Lov}}^{\otimes d}$ violates $\sum_{a \in \{2,3\}^d} p(a) \le 1$ exponentially ($(p_1^*(2) + p_1^*(3))^d \approx 1.158834^d \gg 1$), solving the exact $B_d$-symmetrized LP on $C_7^{\boxtimes d}$ yields:
- $d = 1$: `3.000000` ($0.904250\,\vartheta$)
- $d = 2$: `10.500000` ($3.240370^2 = 0.953946\,\vartheta^2$)
- $d = 3$: `36.331540` ($3.312033^3 = 0.994914\,\vartheta^3$)
- **$d = 4..8$: EXACT $\vartheta(C_7)^d$** (`121.152193`, `401.942659`, `1333.511977`, `4424.148958`, `14677.853918`; ratio $= 1.000000$).

*Exact mechanism of collapse:* Once $d \ge 4$, the average $K_2^d$ clique sum of a $\vartheta(C_7)^d$-sized measure drops to $(\vartheta(C_7)/3.5)^d \le 0.8073 < 1$. The $\{\pm 3\}$-kernel modes then redistribute mass into mixed-edge orbits (e.g., `(0,1,2,1)` at $p = 0.0946$, `(0,3,1,0)` at $p = 0.1544$) so every clique sum is $\le 1$ while **all** active nonzero Fourier modes vanish identically ($\hat{p}^*(\omega) = 0$ for all $\omega \in \{0,\pm 1,\pm 2\}^4 \setminus \{0\}$).  
*Diagnostic corollary:* Any fixed-order linear constraint with constant RHS $= 1$ (clique sums, triangle inequalities $p(a)+p(b)-p(a-b)\le 1$, or fixed-$r$ subgraph sums $C_7^r \boxtimes K_2^{d-r}$) dilutes exponentially at rate $\le (0.9479)^d$ and collapses to $\vartheta(C_7)^d$.

### Lemma W0.3 (Induced-Disjoint-Union & Induced-$\bar{K}_\alpha$ Barrier for Catalytic Minrank)
For any field $\mathbb{F}$, integer $k \ge 1$, and catalyst graph $H$, both $C_7^{\boxtimes k} \boxtimes \bar{K}_{\alpha(H)}$ and $\bar{K}_{\alpha(C_7^{\boxtimes k})} \boxtimes H$ are induced subgraphs of $C_7^{\boxtimes k} \boxtimes H$. By monotonicity and disjoint-union additivity of Haemers minrank:
$$\frac{\mathrm{minrk}_{\mathbb{F}}(C_7^{\boxtimes k} \boxtimes H)}{\Theta(H)} \ge \max\!\left(H_f^{\mathbb{F}}(C_7^{\boxtimes k})\frac{\alpha(H)}{\Theta(H)},\;\; \alpha(C_7^{\boxtimes k})\frac{\mathrm{minrk}_{\mathbb{F}}(H)}{\Theta(H)}\right).$$
*Consequences:*
1. Every Shannon-tight catalyst ($\Theta(H) = \alpha(H)$, including Kneser graphs, perfect graphs, $\overline{\mathrm{Schl\ddot{a}fli}}$, and $C_7 \boxtimes C_7^c$) is locked at $\ge H_f^{\mathbb{F}}(C_7) = 3.5$ for $k = 1$.
2. For $k = 2, H = C_5$ ($\Theta = \sqrt{5}, \mathrm{minrk} = 3$), $\mathrm{minrk}_{\mathbb{F}}(C_7^{\boxtimes 2} \boxtimes C_5) \ge 10 \cdot 3 = 30 > 24 = \lfloor \vartheta(C_7)^2 \sqrt{5} \rfloor$, killing $C_7^2 \boxtimes C_5$.
3. For $k = 1$, beating $\vartheta(C_7)$ requires a catalyst $H$ with $\Theta(H) > \alpha(H)$ **and** $\mathrm{minrk}_{\mathbb{F}}(H)/\Theta(H) < \vartheta(C_7)/3 \approx 1.10589$ (e.g., killing $P_{37}$ since $3 \cdot \lceil\sqrt{37}\rceil = 21 > 20$; leaving only razor-thin corners like $P_{41}$ if $\mathrm{minrk}(P_{41}) = 7$).

### Lemma W0.4 (Subspace-Coset Partition & Slitted-Torus Rigidity)
1. *(Subspace-Coset Barrier):* For any proper linear subspace $H \subsetneq \mathbb{F}_7^r$ of dimension $k$, every nonzero $c \in H^\perp \setminus \{0\}$ has a cyclic orbit $\{tc : t \in \mathbb{F}_7^*\}$ that hits $\{\pm 3\}$ in every nonzero coordinate, so $H^\perp \setminus \{0\}$ intersects the Lovász kernel $\mathcal{K}$ nontrivially. Restricting the primal Lovász matrix $X^{\otimes r}$ to $H$ and applying Poisson summation yields $7^{r-k}\vartheta(C_7^{\boxtimes r}[H]) > \vartheta(C_7)^r$ strictly.
2. *(Slitted-Torus Barrier):* For any $\delta \in (0, 0.5]$, the slitted torus $B_\delta = [0, 3.5-\delta)^d \subset \mathbb{T}_{3.5}^d$ breaks every 1D 7-cycle into an interval graph (perfect graph), locking its Blichfeldt bound $\left(\frac{3.5}{3.5-\delta}\right)^d \alpha_\infty(B_\delta) \ge 3.5^d$.

---

## 2. Mechanism W1: Hard-Core Statistical Mechanics & Odd-Cycle Frustration of the Slice Transfer Operator

### 2.1 Exact Definitions & Proved Foundations

For any graph $G$, let $Z_G(\lambda) = \sum_{S \in \mathcal{I}(G)} \lambda^{|S|} = \prod_{j=1}^{\alpha(G)} (1 - \lambda / r_j)$ be the hard-core independence polynomial, and let $\lambda_c(G) = \min_j |r_j| > 0$ be the Shearer / Lee–Yang critical fugacity (the closest zero to the origin, always real negative at $-\lambda_c(G)$ by Shearer 1985 / Scott–Sokal 2005).

**Theorem W1.1 (Exact Hard-Core Free-Energy Capacity Equivalence — Proved).**  
For every finite graph $G$ on $n$ vertices and every fixed $\lambda > 0$:
$$\Theta(G) = \lim_{d \to \infty} \left(\ln Z_{G^{\boxtimes d}}(\lambda)\right)^{1/d}.$$
*Proof.* Every subset of a maximum independent set $S^* \in \mathcal{I}(G^{\boxtimes d})$ is independent, giving $Z_{G^{\boxtimes d}}(\lambda) \ge (1+\lambda)^{\alpha(G^{\boxtimes d})}$, hence $\ln Z_{G^{\boxtimes d}}(\lambda) \ge \alpha(G^{\boxtimes d})\ln(1+\lambda)$. Conversely, every $S \in \mathcal{I}(G^{\boxtimes d})$ has $|S| \le M := \alpha(G^{\boxtimes d})$, so $Z_{G^{\boxtimes d}}(\lambda) \le \sum_{k=0}^M \binom{n^d}{k}\lambda^k \le (1 + \lambda n^d)^M$, hence $\ln Z_{G^{\boxtimes d}}(\lambda) \le \alpha(G^{\boxtimes d})(d\ln n + \ln(1+\lambda))$. Taking $d$-th roots and $d \to \infty$ gives equality. $\blacksquare$

**Theorem W1.2 (Exact Odd-Cycle Slice Transfer Operator & Heavy–Heavy Annihilation — Proved).**  
For any odd $n \ge 3$ and $d \ge 1$, define the real symmetric **slice transfer operator** $T_{d-1}(\lambda)$ indexed by $\mathcal{I}(C_n^{\boxtimes (d-1)})$ via
$$\left(T_{d-1}(\lambda)\right)_{A, B} := \lambda^{(|A| + |B|)/2} \, \mathbf{1}\!\left\{A \cap B = \emptyset \;\text{ and }\; A \cup B \in \mathcal{I}(C_n^{\boxtimes (d-1)})\right\}.$$
Then:
1. $Z_{C_n^{\boxtimes d}}(\lambda) = \mathrm{Tr}\!\left(T_{d-1}(\lambda)^n\right) = \sum_{j=1}^{M} \mu_j(\lambda)^n$, where $\mu_1(\lambda) \ge \dots \ge \mu_M(\lambda)$ are the real eigenvalues of $T_{d-1}(\lambda)$, and $\alpha(C_n^{\boxtimes d}) = \lim_{\lambda \to \infty} \frac{\ln \mathrm{Tr}(T_{d-1}(\lambda)^n)}{\ln \lambda}$.
2. Partition $\mathcal{I}(C_n^{\boxtimes (d-1)}) = \mathcal{H} \sqcup \mathcal{L}$ into **heavy** sets ($|A| > \frac{1}{2}\alpha_{d-1}$) and **light** sets ($|A| \le \frac{1}{2}\alpha_{d-1}$), and let $S = \operatorname{diag}(+1|_{\mathcal{H}}, -1|_{\mathcal{L}})$. Decomposing $T_{d-1} = T_+ + T_-$ with $T_\pm = \frac{1}{2}(T_{d-1} \pm S T_{d-1} S)$ gives:
   $$(T_+)_{\mathcal{H}, \mathcal{H}} \equiv 0 \quad \text{(Heavy–Heavy annihilation!)},$$
   because $|A| > \frac{1}{2}\alpha_{d-1}$ and $|B| > \frac{1}{2}\alpha_{d-1}$ with $A \cap B = \emptyset$ imply $|A \cup B| > \alpha_{d-1}$.
3. Consequently, for odd $n$, $\mathrm{Tr}(T_{d-1}^n) = \frac{1}{2}\mathrm{Tr}((T_+ + T_-)^n + (T_+ - T_-)^n)$ cancels **every** word containing an odd number of $T_-$ steps (in particular, the leading bipartite pair $\pm \lambda^{\alpha_{d-1}/2}$ from $A^* \leftrightarrow \emptyset$, which gives $\lambda^{4\alpha_{d-1}}$ in $C_8 \boxtimes C_7^{\boxtimes (d-1)}$ and cancels identically in $C_7^{\boxtimes d}$).

**Theorem W1.3 (Shearer–Lovász Critical Fugacity Identity — Proved).**  
For every odd cycle $C_n$ ($n \ge 3$), $Z_{C_n}(\lambda) = \mathrm{Tr}(T_0(\lambda)^n)$ has exact roots $r_k = -\frac{1}{4\cos^2((2k-1)\pi/(2n))}$ ($k = 1, \dots, (n-1)/2$). Its Shearer critical fugacity $\lambda_c(C_n) = |r_1| = \frac{1}{2(1+\cos(\pi/n))}$ satisfies
$$\vartheta(C_n) = n\left(1 - 2\lambda_c(C_n)\right) = \frac{n\cos(\pi/n)}{1+\cos(\pi/n)}.$$

### 2.2 Candidate Upper-Bound Mechanism W1.4: Gauge-Symmetrized Odd-Cycle Frustration & Spectral-Pairing Defect

In Theorem W1.2, every surviving word in $\mathrm{Tr}(T_{d-1}(\lambda)^7)$ must contain an **odd** number ($1, 3, 5,$ or $7$) of Light–Light transitions $T_+|_{\mathcal{L},\mathcal{L}}$. While a single Light–Light transition can still reach weight $\lambda^{\frac{1}{2}\alpha_{d-1}}$ at the boundary $|A| = |B| = \frac{1}{2}\alpha_{d-1}$ (allowing $3.5 \alpha_{d-1}$ if unpenalized), global 7-cycle closure forces the 7 slices $(S_0, \dots, S_6)$ to pack compatibly inside $C_7^{\boxtimes (d-1)}$ without exceeding $\alpha(C_7^{\boxtimes d})$.

Define the **dimensionless odd-cycle frustration ratio**:
$$\rho_{\mathrm{frust}}(d, \lambda) := \frac{8}{7} \cdot \frac{\ln Z_{C_7 \boxtimes C_7^{\boxtimes (d-1)}}(\lambda)}{\ln Z_{C_8 \boxtimes C_7^{\boxtimes (d-1)}}(\lambda)} = \frac{8}{7} \cdot \frac{\ln \mathrm{Tr}(T_{d-1}(\lambda)^7)}{\ln \mathrm{Tr}(T_{d-1}(\lambda)^8)}.$$
As $\lambda \to \infty$, $\rho_{\mathrm{frust}}(d, \lambda) \to \frac{\alpha(C_7^{\boxtimes d})}{3.5 \cdot \alpha(C_7^{\boxtimes (d-1)})}$ (since $\alpha(C_8 \boxtimes G) = 4\alpha(G)$ for every graph $G$).

**Candidate Lemma W1.4 (Gauge-Optimized Odd-Cycle Spectral Bound — Open Attack):**  
For any positive diagonal similarity $D$ and involution $S$ (not restricted to the single size threshold $\frac{1}{2}\alpha_{d-1}$, e.g. tilting by local neighborhood saturation or Fourier-slice overlap), write $D T_{d-1}(\lambda) D^{-1} = T_+ + T_-$. Bounding $\mathrm{Tr}(T_{d-1}^7) = \frac{1}{2}\mathrm{Tr}((T_+ + T_-)^7 + (T_+ - T_-)^7)$ via the **bipartite spectral-pairing defect** $\delta_k(\lambda) := \mu_k(\lambda) + \mu_{M+1-k}(\lambda)$ yields:
$$\mathrm{Tr}(T_{d-1}(\lambda)^7) = \sum_{k=1}^{\lfloor M/2 \rfloor} \left(\mu_k^7 + \mu_{M+1-k}^7\right) + \mu_{(M+1)/2}^7 = \sum_{k=1}^{\lfloor M/2 \rfloor} \delta_k \sum_{r=0}^6 \mu_k^r \mu_{M+1-k}^{6-r} + \mu_{(M+1)/2}^7.$$
**Core Question for Phase B/C:** Does the leading bipartite defect $\delta_1(\lambda)$ (and the unpaired spectral band of $T_{d-1}(\lambda)$) exhibit a **strictly sub-Lovász tropical scaling** on $C_7^{\boxtimes d}$ relative to $C_5^{\boxtimes d}$? Moreover, can we upper-bound $\rho_{\mathrm{frust}}(d, \lambda)$ directly at **finite** $\lambda = O(1)$ (where Theorem W1.1 guarantees the exact same asymptotic rate $\Theta(C_7)$!) via a non-bipartite cavity / loop-series inequality that sees the 7-cycle frustration?

---

## 3. Mechanism W2: Wrapping-Torus Multiplicative-Orthogonality Moment System & Non-Diluting 4-Point Box-Correlation Obstruction

### 3.1 Exact Multiplicative-Orthogonality Reformulation (Proved)

Let $c_k := \cos(2\pi k / 7)$ for $k \in \{0, 1, 2, 3\}$:
$$c_0 = 1,\quad c_1 = \cos\frac{2\pi}{7} \approx 0.623490,\quad c_2 = \cos\frac{4\pi}{7} \approx -0.222521,\quad c_3 = -\cos\frac{\pi}{7} \approx -0.900969.$$
For any $S \in \mathcal{I}(C_7^{\boxtimes d})$, let $q_S(\omega) := \frac{|\hat{1}_S(\omega)|^2}{7^d |S|}$ be the normalized Fourier power distribution on $\mathbb{Z}_7^d$ ($\sum_\omega q_S(\omega) = 1$, $q_S(0) = |S|/7^d$), and define the $d$ random variables $Z_j(\omega) := \cos(2\pi \omega_j / 7) \in \{c_0, c_1, c_2, c_3\}$.

**Theorem W2.1 (Exact Multiplicative-Orthogonality & Continuous-Torus Conservation Family — Proved).**  
1. For every $S \in \mathcal{I}(C_7^{\boxtimes d})$ and every nonempty subset $I \subseteq \{1, \dots, d\}$,
   $$\mathbb{E}_{\omega \sim q_S}\!\left[\prod_{j \in I} Z_j\right] = 0.$$
   Equivalently, $\mathbb{E}_{q_S}\!\left[\prod_{j=1}^d (1 + 2\beta_j Z_j)\right] = 1$ identically for all $\beta \in \mathbb{R}^d$ (unifying the Lovász kernel $\beta = \frac{1}{2\cos(\pi/7)}$, the continuous-torus unit-cube tent kernel $\beta = +1/2$, and the Haar wavelet kernel $\beta = -1/2$).
2. Lovász's 1979 bound is the **one-line moment inequality**
   $$1 = \mathbb{E}_{q_S}\!\left[\prod_{j=1}^d \left(1 - \frac{Z_j}{c_3}\right)\right] \ge q_S(0) \left(1 - \frac{1}{c_3}\right)^d = \frac{|S|}{\vartheta(C_7)^d},$$
   uniquely saturated among product measures by the Bernoulli distribution $q_{\mathrm{Lov}}^{\otimes d}$ on $\{c_0, c_3\}^d$ with $\mathbb{P}(Z_j = c_0) = \vartheta(C_7)/7$, $\mathbb{P}(Z_j = c_3) = 1 - \vartheta(C_7)/7$, which has $n_1 = n_2 = 0$ identically.
3. By the Hirschman / Donoho–Stark entropic uncertainty principle on $\mathbb{Z}_7^d$, $H(q_S) \ge d\ln 7 - \ln |S|$, with equality iff $S$ is a coset of a subgroup of $\mathbb{Z}_7^d$.

### 3.2 Breaking the $d = 4$ Collapse: The Non-Diluting 4-Point Box-Correlation System

Why did $\varphi_{\mathrm{Boch+Clq}}$ collapse at $d = 4$ (Lemma W0.2)? Because it constrained only the 2-point correlation $p_2(a)$ against fixed-RHS inequalities ($\le 1$). For any genuine $S \in \mathcal{I}(C_7^{\boxtimes d})$, define the **4-point Box-Correlation** (the autocorrelation of the shift-intersection set $S_a = S \cap (S - a)$):
$$Q_S(a, b) := \frac{1}{|S|} \left|\{x \in S : x, x+a, x+b, x+a+b \in S\}\right| \qquad (a, b \in \mathbb{Z}_7^d).$$

**Proposition W2.2 (Exact Non-Diluting Constraints on $Q_S(a, b)$ — Proved).**  
For every $S \in \mathcal{I}(C_7^{\boxtimes d})$ of size $N = |S|$, $Q_S(a, b)$ satisfies:
1. *(Symmetry & Boundary):* $Q_S(a, b) \ge 0$, $Q_S(0,0) = 1$, $Q_S(a, 0) = Q_S(0, a) = p_2(a)$, and $Q_S(a, b) = Q_S(b, a) = Q_S(-a, b) = Q_S(a, -b)$.
2. *(4-Way Packing Exclusion):* $Q_S(a, b) = 0$ whenever any of $a, b, a+b,$ or $a-b$ lies in $E_0 = \{0, \pm 1\}^d \setminus \{0\}$.
3. *(Slice Bochner Positivity):* For every fixed $a \in \mathbb{Z}_7^d$, $\widehat{Q_S(a, \cdot)}(\omega) = \frac{1}{|S|}|\widehat{1_{S_a}}(\omega)|^2 \ge 0$ for all $\omega \in \mathbb{Z}_7^d$.
4. *(Non-Diluting Quadratic Marginal Coupling):* For every $a \in \mathbb{Z}_7^d$,
   $$\sum_{b \in \mathbb{Z}_7^d} Q_S(a, b) = N \cdot p_2(a)^2.$$
   Summing over $a$ yields the exact additive-energy coupling $\sum_{a, b} Q_S(a, b) = E(S)/|S| = N \sum_a p_2(a)^2$, and on the Fourier side $\sum_{a,b} Q_S(a, b)\chi_\omega(a) = \frac{N}{7^d} (\hat{p}_2 * \hat{p}_2)(\omega) \ge 0$.

**Candidate Theorem / Structural Conjecture W2.3 (Breaking the $d = 4$ Fake Solution & Extensive Entropic Separation):**
- *(Finite-$d$ Testable Claim):* Unlike the 2-point Bochner+Clique relaxation (which collapses to $\vartheta(C_7)^4$ at $d=4$ via a smooth non-Boolean $p^*$), the **4-Point Box-Correlation Feasibility Program** (Proposition W2.2 with $N = \vartheta(C_7)^d$, enforced via slice-Bochner positivity + 4-way exclusion + quadratic marginal $\sum_b Q(a,b) = N p_2(a)^2$) **infeasibly separates** $p^*$ at $d = 4$ and achieves a strict improvement over $\vartheta(C_7)^d$ for $d = 4$ (and asymptotically, if the slice-Bochner coupling on the enhanced Cayley graphs $G_a^{(d)}$ prevents flattening of $p_2(a)$).
- *(Tier 2 Structural Conjecture on Near-Lovász Packings):* For any sequence $S_d \in \mathcal{I}(C_7^{\boxtimes d})$ with $|S_d| \ge (\vartheta(C_7) - \varepsilon)^d$, the Hirschman excess entropy $\Delta H(S_d) := H(q_{S_d}) - (d\ln 7 - \ln|S_d|)$ grows **extensively** ($\Delta H(S_d) = \Omega(d)$), forcing a strict positive coordinate fraction $\frac{1}{d}\mathbb{E}_{q_{S_d}}[n_1 + n_2] \ge c_* > 0$ — in sharp contrast to subgroup-saturating codes like $C_5^2$ and $C_7 \boxtimes C_7^c$ where $\Delta H = 0$ identically!

---

## 4. Explicit Sanity Checks ($C_5 / C_5^2$, $C_7 \boxtimes C_7^c$, and Complement-Product Lock)

Both W1 and W2 are **direct asymptotic $C_7^{\boxtimes d}$ mechanisms** (not single-letter $\boxtimes$-submultiplicative functionals $\varphi(G)$), so they are structurally exempt from the single-letter Complement-Product Lock ($\varphi(C_7^c) > 2.109916264$). Both satisfy all soundness checks:

1. **$C_5$ and $C_5^{\boxtimes 2}$ ($\Theta(C_5) = \sqrt{5}$):**
   - *Under W1:* Exact computation (pre-verified) gives $Z_{C_5^2}(\lambda) = \mathrm{Tr}(T_1^{(C_5)}(\lambda)^5) = 1 + 25\lambda + 200\lambda^2 + 600\lambda^3 + 575\lambda^4 + 10\lambda^5$. The 5-cycle of size-1 independent sets $\{0\}\to\{2\}\to\{4\}\to\{1\}\to\{3\}\to\{0\}$ generates an unpaired eigenvalue $+\lambda$, yielding $\alpha(C_5^2) = 5 = \vartheta(C_5)^2$. W1 does **not** falsely refute $\Theta(C_5) = \sqrt{5}$.
   - *Under W2:* For the pentagon subgroup $S_{C_5^2} = \{(x, 2x)\}$, $p_2 = 1_{S_{C_5^2}}$, $Q_S(a, b) = 1_{S_{C_5^2}}(a) 1_{S_{C_5^2}}(b)$, which satisfies every constraint of Proposition W2.2 with $N = 5 = \vartheta(C_5)^2$, zero active Fourier leakage, and **exact Hirschman equality** $\Delta H(S_{C_5^2}) = 0$.
2. **$C_7 \boxtimes C_7^c$ ($\Theta(C_7 \boxtimes C_7^c) = 7$):**
   - *Under W1:* Exact computation gives $Z_{C_7 \boxtimes C_7^c}(\lambda) = 1 + 49\lambda + 833\lambda^2 + 6027\lambda^3 + 19257\lambda^4 + 25823\lambda^5 + 11515\lambda^6 + 14\lambda^7$, recovering exact $\alpha = 7$ (the 14 diagonal cosets).
   - *Under W2:* The diagonal subgroup $S_{\mathrm{diag}} = \{(x, x)\}$ has $Q_S(a, b) = 1_{S_{\mathrm{diag}}}(a) 1_{S_{\mathrm{diag}}}(b)$, satisfying Proposition W2.2 with $N = 7$ and $\Delta H(S_{\mathrm{diag}}) = 0$.
3. **Why $C_7^{\boxtimes d}$ is Fundamentally Different from $C_5^2$ and $C_7 \boxtimes C_7^c$:**
   In both $C_5^2$ and $C_7 \boxtimes C_7^c$, there exists a **subgroup** $S$ of size $\vartheta$ achieving $\Delta H(S) = 0$ and $p_2(a) \in \{0, 1\}$. On $C_7^{\boxtimes d}$, every subgroup has size $7^r$ with $7^{r/d} \le 7^{3/5} \approx 3.2141 < 3.2588 < \vartheta(C_7)$ (for $d=5$; and in general no subgroup can saturate $\vartheta(C_7)^d$ since $\log_7 \vartheta(C_7) \approx 0.6163$ is irrational and subgroup duals cannot avoid active modes, cf. Lemma W0.4). Thus any near-Lovász packing on $C_7^{\boxtimes d}$ is forced to be **non-linear** with $\Delta H(S_d) > 0$.

---

## 5. Concrete Numerical Probe Spec for `@oracle-coder` (Phase B)

All probes are designed for `gen1/oracle/` using `lab_harness.py` under single-threaded `prlimit --as=2147483648` and `<= 30s` each:

1. **Probe W-P1 (Transfer-Operator Spectrum, Frustration Ratio & Slice Balance):**
   - Construct exact $T_1^{(C_5)}(\lambda)$ ($11 \times 11$), $T_1^{(C_7^c)}(\lambda)$ ($15 \times 15$), and $T_1^{(C_7)}(\lambda)$ ($29 \times 29$) for $\lambda \in \{0.1, 1, 10, 100, 10^4\}$.
   - Report: (a) top-5 positive eigenvalues $\mu_k$, bottom-5 negative eigenvalues $\mu_{M+1-k}$, and bipartite pairing defects $\delta_k(\lambda) = \mu_k + \mu_{M+1-k}$; (b) frustration ratio $\rho_{\mathrm{frust}}(\lambda) = \frac{8}{7}\frac{\ln\mathrm{Tr}(T^7)}{\ln\mathrm{Tr}(T^8)}$ for $C_7^2$ (and $\frac{6}{5}\frac{\ln\mathrm{Tr}(T^5)}{\ln\mathrm{Tr}(T^6)}$ for $C_5^2$); (c) Lee–Yang zero summary ($\lambda_c$, $R_{\max}$, $\max\mathrm{Re}(r_j)$).
   - For witnesses $S_2, S_3, S_4, S_5, S_{5,\mathrm{lin}}, S_{10}$, compute the 7-slice cardinalities $(|S_0|, \dots, |S_6|)$ along each coordinate, reporting $\max_t |S_t| / \alpha_{d-1}$, $\min_t |S_t| / \alpha_{d-1}$, and the Heavy/Light transition pattern of $(S_0, \dots, S_6)$ around $\mathbb{Z}_7$.

2. **Probe W-P2 (4-Point Box-Correlation & $d = 4$ Fake-Solution Infeasibility Test):**
   - For $S_1..S_5, S_{5,\mathrm{lin}}, C_5^2, C_7 \boxtimes C_7^c$, compute exact additive energy $E(S)$, normalized ratio $E(S)/(|S|^2 \vartheta^d)$, $\max_{a \neq 0} p_2(a)$, and $\max_{a \notin E_0 \cup 0} |S_a| / \vartheta(G_a^{(d)})$ (for $d \le 3$).
   - **Critical $d = 2, 3, 4$ Feasibility Test:** For the exact $d = 4$ Bochner+Clique optimal solution $p^*(a)$ (Lemma W0.2, `val = 121.152193`), test whether there exists a $B_4$-invariant (or general, for $d = 2, 3$) 4-point Box-Correlation $Q(a, b) \ge 0$ satisfying Proposition W2.2 (4-way edge exclusion, slice-Bochner $\widehat{Q(a, \cdot)} \ge 0$, and exact marginal $\sum_b Q(a, b) = N p^*(a)^2$). If infeasible at $d = 4$ for $N = \vartheta(C_7)^4$, report the maximum feasible $N$ (or minimum marginal residual) — this directly tests whether Proposition W2.2 breaks the $d = 4$ collapse!

3. **Probe W-P3 (Multiplicative-Orthogonality Moments & Hirschman Excess Entropy of $q_S$):**
   - Across $S_1..S_5, S_{5,\mathrm{lin}}, S_{10}, C_5^2, C_7 \boxtimes C_7^c$, AND the $d = 4..8$ Bochner+Clique fake solutions $p^*$, compute:
     (a) mean coordinate-type fractions $\frac{1}{d}\mathbb{E}_{q_S}[(n_0, n_1, n_2, n_3)]$;
     (b) Shannon entropy $H(q_S)/(d\ln 7)$ and **Hirschman excess entropy** $\Delta H(S) / d = \frac{H(q_S) - (d\ln 7 - \ln|S|)}{d}$;
     (c) variance $\mathrm{Var}_{q_S}(Z_1)$ and pairwise squared correlation $\mathbb{E}_{q_S}[Z_1^2 Z_2^2] - (\mathbb{E}_{q_S}[Z_1^2])^2$ (note: for $q_{\mathrm{Lov}}^{\otimes d}$, $Z_1, Z_2$ are independent so this vanishes, whereas Boolean realizability forces strong higher-order correlation!).

4. **Probe W-P4 (Catalytic Minrank Surviving-Window Audit):**
   - Enumerate small vertex-transitive graphs $H$ with $\Theta(H) > \alpha(H)$ (Paley $P_q$ for $q \le 61$, $C_5^{\boxtimes m}$, odd cycles $C_9, C_{11}$) and filter by Lemma W0.3 to identify all surviving catalytic targets $(k, H)$ with $|V(C_7^{\boxtimes k} \boxtimes H)| \le 500$ that admit an integer $r \in (\Theta(C_7)^k\Theta(H), \vartheta(C_7)^k\Theta(H))$.

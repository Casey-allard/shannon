# Stage 1 Position Paper — E1: Statistical Field Theory & Zero-Temperature Hard-Core Contour Theory

**Theorist:** `E1` (Pirogov–Sinai Contours / Lee–Yang Zero-Free Hard-Core Cluster Expansion)  
**Target Door:** `UB-1` ($\limsup_{d \to \infty} \alpha(C_7^{\boxtimes d})^{1/d} < \vartheta(C_7) \approx 3.3176672074$)  
**Core Anchors:** `CORE_THEORY_MAP.md`, `MECHANISM_BLUEPRINT_AUDIT.md`, `DEAD_ENDS_REGISTRY.md`, `m1_idempotence_scaling.json`, `m2_holonomy_and_blocking.json`, `m3_ultrahigh_d_scaling.json`, `ShannonC7/*.lean`  

---

## 0. Executive Verdict: Sharp Refutation of Classical E1 + One Narrow Surviving Mutation (`E1*`)

After a rigorous first-principles audit of Pirogov–Sinai contour theory, Mayer / Kotecký–Preiss / Fernandez–Procacci cluster expansions, Dobrushin uniqueness, Lee–Yang analytic continuation, and reflection positivity on $C_7^{\boxtimes d}$, our verdict has **two strict halves**:

1. **Formal Refutation of Classical Statistical-Field-Theory Upper Bounds (`O1–O5`):**  
   Every standard hard-core partition-function upper-bound mechanism on $Z_d(\lambda) = \sum_{I \in \mathcal{I}(C_7^{\boxtimes d})} \lambda^{|I|}$ **provably fails** to beat $\vartheta(C_7)$ at large $d$ (and already breaks past $d \ge 6$). In particular, we refute the naive hope that `{+2: 58%, +3: 42%}` minimal-separation jamming (`M2`) or the $d=6$ `b_1` rebound (`0.00043..0.00091 -> 0.00532`) directly yields a local Peierls contour deficit in $(1/d) \ln Z_d(\lambda)$, and we show that `b_1` rebound and `var_b` explosion at $d=6,7$ are signatures of the **Korobov-crash slab-glass** (`1109, 3686`), *not* universal invariants of arbitrary $3.30^d$ packings.
2. **Exact Surviving Non-Classical Mutation (`E1*` — Occupied-Measure / Dual-$(\sigma, S)$ Chiral Odd-Cycle Action):**  
   Any surviving E1 contribution to `UB-1` **cannot** come from unweighted torus averages (which dilute the $(\vartheta/7)^d \approx 0.474^d$ occupied hard-core set into `Bernoulli`, hitting `D_KL/d < eta_max` at $d \ge 6$) or 1-step slice ratios (`367/108 = 3.3981 > \vartheta`). Instead, it must act through **non-quotiented $\mathbb{Z}_2$-chiral odd-7-cycle holonomy** coupled directly to **exact $\{0,1\}$ $(\sigma, S = B_d \sigma)$ idempotence** via an **occupied-site / $2^d$-box-conditioned** defect operator (`E1*-Occ` + `E1*-Hol`), bridged to `E2` (discrete idempotence uncertainty) and `E3` (Rauzy tile discrepancy). We give explicit `C_5 / C_7^c / C_7` kill-switches to falsify or validate `E1*` cleanly on the blackboard before any compute.

---

## 1. Exact Mathematical Refutation of Classical E1 Mechanisms (`O1–O5`)

Let $G_d = C_7^{\boxtimes d}$ on vertex set $\mathbb{Z}_7^d$ ($N = 7^d$, closed neighborhood $N[x] = x + \{-1,0,1\}^d$, degree $\Delta_d = 3^d - 1$), and let
$$Z_d(\lambda) = \sum_{I \in \mathcal{I}(G_d)} \lambda^{|I|} = \sum_{k=0}^{\alpha_d} i_k(G_d)\,\lambda^k \qquad (\lambda > 0).$$
To extract $\alpha_d := \alpha(G_d)$ from $Z_d(\lambda)$ at $\lambda > 1$, one has $\alpha_d \le \frac{\ln Z_d(\lambda)}{\ln \lambda}$. Five independent structural obstructions block classical statistical mechanics from bounding $\alpha_d^{1/d} < \vartheta(C_7)$ via this route:

### Obstruction `(O1)`: Sub-Extensive Density + Exponential Coordination Kills Dobrushin Uniqueness & Low-$\lambda$ Kotecký–Preiss
- **Dobrushin uniqueness breakdown:** Flipping one neighbor $v \in N(u)$ shifts the single-site conditional occupancy $\mathbb{P}(\sigma_u = 1 \mid \sigma_{N(u)})$ by at most $\frac{\lambda}{1+\lambda}$ (when all other neighbors in $N(u)$ are unoccupied). Since $|N(u)| = \Delta_d = 3^d - 1$, Dobrushin's criterion $\sum_{v \in N(u)} C_{uv} < 1$ requires:
  $$\lambda < \frac{1}{3^d - 2}.$$
- **Kotecký–Preiss / Shearer / Fernandez–Procacci breakdown:** Standard Kotecký–Preiss for monomer polymers of weight $|\lambda|$ and exclusion degree $\Delta_d = 3^d - 1$ converges only for $|\lambda| \le \frac{1}{e \cdot 3^d}$ (matching the Scott–Sokal / Shearer alternating-sign radius). The improved **Fernandez–Procacci (2007)** condition replaces $\Delta_d |\lambda| e^a$ by the neighborhood independence polynomial $\Xi_{N(x)}(|\lambda| e^a) - 1$; however, $N[0] = \{-1,0,1\}^d$ induces $P_3^{\boxtimes d}$, whose corners $\{-1,+1\}^d$ form a **$2^d$-claw** $K_{1,2^d} \subset N(0)$ ($\alpha(N(0)) = 2^d$). Thus $\Xi_{N(0)}(\xi) \ge (1+\xi)^{2^d}$, forcing Fernandez–Procacci convergence down to $|\lambda| \le O(2^{-d})$.
- **Density shortfall & doubly exponential fugacity scale:** At the tree-uniqueness threshold $\lambda_c \sim e \cdot 3^{-d}$, typical hard-core sets have size $\sim (7/3)^d \approx 2.333^d \ll 3.2588^d$. Conversely, every independent set $I$ of size $M = c^d$ satisfies the exact sum rule $\sum_{v \in \mathbb{Z}_7^d} |N[v] \cap I| = 3^d M$, so the average blocking multiplicity outside $I$ is $\lambda_{\mathrm{hit}} \approx (3c/7)^d \approx 1.4219^d$ (`M2`: `5.402` at $d=5$, `6.928` at $d=6$, `9.828` at $d=7$). Overcoming the entropic blocking penalty $(1-\rho)^{3^d} \sim \exp(-(3\vartheta/7)^d)$ to stabilize equilibrium density $(\vartheta/7)^d$ forces:
  $$\lambda_{\mathrm{eq}} \sim \left(\frac{\vartheta}{7}\right)^d \exp\!\left(\left(\frac{3\vartheta}{7}\right)^d\right) \approx \exp\!\left(1.4219^d\right).$$
  At any fixed $\lambda = O(1)$, sub-maximal sets of size $k \sim (7/3)^d$ contribute combinatorial multiplicity $\binom{7^d}{(7/3)^d} \sim \exp(d \cdot (7/3)^d \ln 3)$, while $Z_d(\lambda) \ge (1+\lambda)^{\alpha_d}$ makes $\frac{\ln Z_d(\lambda)}{\ln \lambda} \ge \alpha_d \frac{\ln(1+\lambda)}{\ln \lambda}$ tight only up to $\lambda$-dependent prefactors unless $\ln Z_d(\lambda)$ itself is bounded to $\vartheta^d \ln \lambda$ accuracy.

### Obstruction `(O2)`: Lee–Yang Complex-Zero Pinching Blocks Analytic Continuation from $\lambda = 0$
- At $d=1$, $C_7$ is claw-free and $Z_1(\lambda) = 1 + 7\lambda(1+\lambda)^2$ has three real negative roots ($\lambda_1 \approx -0.2630$, $\lambda_2 \approx -0.409$, $\lambda_3 \approx -1.328$).
- For **every $d \ge 2$**, $C_7^{\boxtimes d}$ is **not claw-free** because $\{-1,+1\}^d \subset N(0)$ yields an induced $K_{1,2^d}$. Already $Z_{K_{1,2^d}}(\lambda) = (1+\lambda)^{2^d} + \lambda$ has complex zeros at distance $O(d \cdot 2^{-d})$ from $\lambda = -1$, while on the full graph $G_d$, complex Lee–Yang zeros enter $|\lambda| = O(3^{-d})$ and pinch toward the positive real axis above $\lambda_c(\Delta_d) \sim e \cdot 3^{-d}$ (Scott–Sokal / Peters–Regts). Consequently, Barvinok-type zero-free analytic continuation of $\ln Z_d(\lambda)$ from $\lambda = 0$ to $\lambda > 1$ requires navigating a zero-free corridor of exponentially vanishing width $O(3^{-d})$, needing $\exp(\Omega(3^d))$ Taylor coefficients.

### Obstruction `(O3)`: High-$\lambda$ Pirogov–Sinai Fails Every Axiom (Unknown Non-Perron Ground State, Zero Peierls Gap, Double Percolation/Void Catastrophe)
Standard high-$\lambda$ ($\lambda \to \infty$) Pirogov–Sinai (or Galvin–Kahn bipartite Peierls bounds) breaks on $C_7^{\boxtimes d}$ in three fatal ways:
1. **No periodic ground state & circularity:** On $Q_d$, bipartiteness fixes $\alpha(Q_d) = 2^{d-1}$ a priori. On $C_7^{\boxtimes d}$, $\vartheta(C_7)^d$ is **non-Perron** (`NonPerronBarrier.lean`, cubic `t^3 + 7t^2 - 49t + 49 = 0` with $\lambda_3 \approx -11.591794$, conjugate multiplier $r_2 = \frac{1}{2\cos(3\pi/7)} \approx 2.246980 > 1$). Expanding $Z_d(\lambda) = \lambda^{\alpha_d}(i_{\alpha_d} + i_{\alpha_d-1}\lambda^{-1} + \dots)$ around an unknown $\alpha_d$ cannot bound $\alpha_d < \vartheta^d$ without circularity.
2. **Phason degeneracy & zero-energy walls:** `M2` exhibits four inequivalent `367`-crystals at $d=5$ (distinct `sum_mod256` classes `120, 228, 44, 164`), `32` polymorphs (`R1`), and nonzero `1-hit` boundary fraction `b_1 > 0` across all $d=1..7$ (`620` fragile sites in `1109` at $d=6$; `1,262` in `3686` at $d=7$), permitting $\Delta |I| = 0$ vertex swaps and zero-energy phason flips that destroy the Pirogov–Sinai Peierls gap $\Delta E(\gamma) \ge \tau |\gamma|$.
3. **Simultaneous Ball Percolation & Box/Fiber Void Dominance (`M2`, `M3`):**
   - In the **$3^d$-ball covering** ($b_0 = 0$), two balls $N[x], N[y]$ overlap iff $|x_j - y_j|_{\mathbb{Z}_7} \le 2$ for all $j$ (volume $5^d - 3^d$ around $x$). At density $(c/7)^d$, each $x \in I$ overlaps $\sim (5c/7)^d \approx 2.370^d$ other particles (`M2`: `mean_b_out` rises `1.50 -> 2.05 -> 2.77 -> 3.77 -> 5.40 -> 6.93 -> 9.83`), percolating into one giant cluster.
   - In the **$2^d$-box packing** ($S = B_d \sigma \in \{0,1\}^{\mathbb{Z}_7^d}$, `redteam_ub1` Isomorphism I), occupied volume fraction is $2^d |I| / 7^d \le (2\vartheta/7)^d = 0.947905^d \to 0$ (`2.87e-11` at $d=340$ in `M3`; even on $C_5^d$, $(2\sqrt{5}/5)^d = 0.8944^d \to 0$).
   - In **1D/2D axis fibers** (`M2`), empty fractions reach `line_fracs[0] = 0.9704` (`d=7`) and `plane_occ[0] = 291,533 / 352,947 = 82.6%` (`d=7`). Thus **neither** particles, boxes, voids, nor low-$d$ fibers form dilute localized contours.

### Obstruction `(O4)`: Failure of Reflection Positivity (RP) & 1-Axis Trace Bounds (`Wall 20`, `SlicePotentialBarrier.lean`)
Writing $Z_d(\lambda) = \operatorname{Tr}(W_{d-1}(\lambda)^7)$ via the $\mathcal{I}(C_7^{\boxtimes (d-1)})$-indexed transfer matrix $(W_{d-1}(\lambda))_{A,B} = \lambda^{(|A|+|B|)/2}\mathbf{1}[A\sqcup B \in \mathcal{I}(C_7^{d-1})]$:
- **Single-edge RP fails:** Reflecting $\mathbb{Z}_7$ across the edge $(3,4)$ couples $\Lambda_+ = \{1,2,3\}$ to $\Lambda_- = \{6,5,4\}$ via $C = \begin{pmatrix} 1 & 1 \\ 1 & 0 \end{pmatrix}$ ($\det C = -1 < 0$, indefinite!).
- **Top-eigenvalue sign cancellation:** The bipartite flip $(A,\emptyset) \leftrightarrow (\emptyset, A)$ at $|A| = \alpha_{d-1}$ creates eigenvalues $\mu_\pm \approx \pm \lambda^{\alpha_{d-1}/2}$, whose 7th powers $\mu_+^7 + \mu_-^7$ cancel at leading order $\lambda^{3.5\alpha_{d-1}}$. Every chessboard, RP, Schatten-7, or operator-norm bound discards this sign cancellation and collapses to $3.5 \cdot \alpha_{d-1}$ (`10.50` at $d=2$, `3.5^d` asymptotically; `SlicePotentialBarrier.lean`). Moreover, $\alpha_5 / \alpha_4 = 367/108 = 3.3981 > \vartheta(C_7)$ proves that **no 1-step slice Peierls ratio $< \vartheta(C_7)$ holds universally**.

### Obstruction `(O5)`: Collapse of Soft-Core Hubbard–Stratonovich & Quadratic $(\sigma, S)$ Field Theories (`Walls 6, 17–18, 21`)
For any $\sigma \in \{0,1\}^{\mathbb{Z}_7^d}$ and $S = B_d \sigma$ ($B_d = (I+T_1)^{\otimes d}$), hard-core independence is equivalent to $\mathcal{V}_{\mathrm{HC}}(\sigma) := \sum_u S(u)(S(u)-1) = 0$. Relaxing via $e^{-t \mathcal{V}_{\mathrm{HC}}(\sigma)}$ ($t > 0$) and applying Hubbard–Stratonovich yields the exact upper bound:
$$Z_d(\lambda) \le Z_{d,t}(\lambda) = \int_{\mathbb{R}^{\mathbb{Z}_7^d}} \prod_u \frac{d\phi_u}{\sqrt{4\pi t}}\,\exp\!\left(-\frac{1}{4t}\sum_u \phi_u^2\right) \prod_{x \in \mathbb{Z}_7^d} \left(1 + \lambda e^{t 2^d + i (B_d^T \phi)(x)}\right).$$
Shifting to the uniform imaginary saddle $\phi_u \to \phi_u + i\mu$ ($\mu = 2t \rho_S$, $\rho_S = (2\vartheta/7)^d$) leaves residual action $+t \cdot 7^d \rho_S(1-\rho_S) > 0$ because on the continuous Lovász saddle $S^* \equiv \rho_S < 1$, $(S^*)^2 - S^* < 0$ (`Wall 20`). Similarly, comparing the exact $\{0,1\}$ Fourier Parseval constraints of $\sigma \in \{0,1\}$ and $S = B_d \sigma \in \{0,1\}$:
$$\sum_{\xi \in \mathbb{Z}_7^d} |\hat{\sigma}(\xi)|^2 = 7^d M, \qquad \sum_{\xi \in \mathbb{Z}_7^d} \left(\prod_{j=1}^d 2\cos^2\frac{\pi \xi_j}{7}\right) |\hat{\sigma}(\xi)|^2 = 7^d M,$$
the dual weights $w(k) = \frac{1}{2\cos^2(\pi k/7)} = [0.5000,\ 0.6160,\ 1.2862,\ 10.0978]$ for $k = 0, \pm 1, \pm 2, \pm 3$ have average $\frac{1}{7}\sum_{k=0}^6 2\cos^2(\pi k/7) = 1$. While a random $\{0,1\}$ $S$-field gives $\operatorname{Var}(B_d^{-1} S) \sim (\vartheta/2)^d \approx 1.6588^d \to \infty$ (since $|\widehat{B_1}(\pm 3)|^{-1} = r_2 = 2.2470$), white-noise `Bernoulli((\vartheta/7)^d)` $\sigma$ satisfies both quadratic Parseval identities automatically while failing hard-core (`Walls 6, 17, 18, 21`).

---

## 2. First-Principles Statistical Field Theory Resolution of the `M2 / M3` Empirical Puzzle

Using the exact Lovász normalized kernel $K_1(0) = \frac{\vartheta}{7}$, $K_1(\pm 1) = \frac{\vartheta r_1}{7}$ ($r_1 = \frac{1}{2\cos(\pi/7)} \approx 0.554958$) and normalized reveal potential $\tilde{P}(y) := (Z_{C_7}^{\otimes d}\sigma)(y) = \sum_{x \in I \cap N[y]} r_1^{\|y-x\|_1}$ ($\mathbb{E}_y[\tilde{P}(y)] = M/\vartheta^d$), every anomaly in `M2` and `M3` receives an exact quantitative explanation:

1. **Deterministic `b_0 = 0` + Hard-Core Separation From `Bernoulli` Past $d \ge 6$ (`M2` vs `M3`):**  
   In `Bernoulli((\vartheta/7)^d)`, `b_0` *also* vanishes as $(1 - (\vartheta/7)^d)^{3^d} \approx \exp(-1.4219^d) \to 0$ (`0.0001` at $d=6$, `0.0000` at $d=7$ in `M2`), which is why unweighted torus averages (`D_KL/d = 0.01516 < eta_max = 0.01789` at $d \ge 6$ in `M3`; `Var(\tilde{P}_1) <= 0.7659^d -> 0`) go blind past $d=6$. **The exact deterministic separation lives on the occupied core $I$ and box support $S$:**
   - For **every true maximal IS**, `self_hit_>1 = 0`, $\mathcal{V}_{\mathrm{HC}}(\sigma) = 0$, and **$\tilde{P}(x) \equiv 1$ for every $x \in I$**.
   - For **`Bernoulli((\vartheta/7)^d)`**, `self_hit_>1 -> 1.000` (`0.975` at $d=4$, `1.000` at $d=6,7$), $\mathbb{E}[\mathcal{V}_{\mathrm{HC}}] \approx 7^d (2\vartheta/7)^{2d} = (4\vartheta^2/7)^d \approx 6.290^d$, and **conditioned on $x \in I$**, $\mathbb{E}_{\mathrm{Bern}}[\tilde{P}(x) \mid x \in I] = 1 + (1 - (\vartheta/7)^d) \approx 2.000 \neq 1$.
   - Unweighted expectations over $\mathbb{Z}_7^d$ miss this $O(1)$ discrepancy $\tilde{P}(x) \approx 2$ vs $1$ because the occupied subset $I$ has exponentially small measure $(\vartheta/7)^d \approx 0.474^d \ll 0.7659^d$.

2. **Why `b_1` Drops Across $d=1..5$ Then Rebounds $10\times$ at $d=6$ (`var_b`: `2.26 -> 8.34 -> 18.97`):**  
   Compare actual `b_1` against the uncorrelated Poisson baseline $b_1^{\mathrm{Pois}} = \lambda_{\mathrm{hit}} e^{-\lambda_{\mathrm{hit}}}$ ($\lambda_{\mathrm{hit}} = M (3/7)^d$):
   - At $d=5$ (`367`, $\lambda_{\mathrm{hit}} = 5.306$): $b_1^{\mathrm{Pois}} = 0.0263$, yet all four $B_5(\phi)$ crystals achieve `b_1 = 0.00043..0.00091` (**$29\text{--}61\times$ smaller**) and `var_b = 2.260..2.277 < 5.338` (`Bernoulli`). They are **hyperuniform Korobov crystals** (`7^5+1 = 44*382`).
   - At $d=6$ (`1109`, $\lambda_{\mathrm{hit}} = 6.872$, $b_1^{\mathrm{Pois}} = 0.00712$), the Korobov resonance disappears (`Wall 13`). Forced into an anisotropic slab-glass (`Pow6Lower`: `32` axial `(2,2,3)` triples, `c_eff = 3.2173`), `1109` develops dense vs sparse slabs, driving `b_1` up $10\times$ to `0.00532` and `var_b` to `8.340 > 7.520` (`Bernoulli`). Similarly at $d=7$ (`3686`, $\lambda_{\mathrm{hit}} = 9.789$, $b_1^{\mathrm{Pois}} = 0.00055$), `b_1 = 0.00154` ($2.8\times$ Poisson) and `var_b = 18.967 > 11.583` (`max_b = 43`).  
   - **Adversarial Self-Critique:** Because `b_1` rebound and `var_b > var_Bern` correlate with the `LB` Korobov crash (`c_eff` dropping from `3.2579` to `3.2173`), **no valid `UB-1` proof may assume large `var_b` or `b_1` holds for hypothetical optimal sets near $\vartheta^d$** (consistent with `UB1-EXP3`, where MCMC packings matched `Bernoulli` MP bulk).

3. **Exact Geometric Origin of `{+2: 58%, +3: 42%}` (`minsep` Bridges) & Why It Escapes Local Quotients:**  
   Two points $x, y \in I$ at minimal 1-axis bridge separation ($|x_j - y_j|_{\mathbb{Z}_7} \in \{2,3\}$ on one axis $j$, and $|x_k - y_k|_{\mathbb{Z}_7} \le 1$ on all $d-1$ transverse axes with $m = \#\{k \neq j : x_k = y_k\}$) satisfy an exact $3^d$-ball overlap dichotomy:
   $$|N[x] \cap N[y]| = \begin{cases} 1 \cdot 3^m 2^{d-1-m} & \text{if } |x_j - y_j|_{\mathbb{Z}_7} = 2, \\ 0 \cdot 3^m 2^{d-1-m} = 0 & \text{if } |x_j - y_j|_{\mathbb{Z}_7} = 3. \end{cases}$$
   In `Bernoulli`, $\pm 2$ and $\pm 3$ bridges occur `50% / 50%`. In true hard-core packings, $\pm 2$ bridges conserve excluded volume (`2*3^d - 3^m 2^{d-1-m}` blocked sites vs maximal `2*3^d`), biasing `minsep` toward `+2` (`58.2%–58.4%` at $d=5..7$), while odd-7-cycle incompatibility forces $\pm 3$ steps (`41.6%–42.3%`, vs `0%` on $C_5$). Crucially, `H4 + marginal` (`Wall 20`) already constrained 2-point and $2^d$-clique 3-point `+2/+3` weights and still collapsed at $d=4$ (`3.3020 > 3.295`, `3.53x` gap decay) via $t(z_1, z_2) \approx p^*(z_1) p^*(z_2)$ once $(2\vartheta/7)^d < 1$.

---

## 3. Wall Audit (`Walls 6, 17–18, 20, 21`) & The Surviving `E1*` Proposal

| E1 Variant | Wall Status | Exact Structural Verdict |
|---|---|---|
| Classical Pirogov–Sinai / Low-$\lambda$ Kotecký–Preiss / Dobrushin / Lee–Yang continuation | **REFUTED (`O1–O5`)** | Collapses to $(7/3)^d$ (`O1`), blocked by $K_{1,2^d}$ complex zeros (`O2`), lacks Peierls gap & dilute contours (`O3`), violates RP (`O4`). |
| Unweighted torus $\tilde{P}_1$ variance, `D_KL`, soft-core Hubbard–Stratonovich, 1D/2D `H1–H4`, 2D-rect MP | **SEALED (`Walls 6, 17–18, 20–21`)** | Blinded past $d=6$ by $0.474^d$ occupied-set dilution (`Var <= 0.7659^d`), $S^* < 1$, and MP/row-permutation invariance of $\Sigma\Sigma^T$. |
| **`E1*` (Surviving Mutation):** Occupied-Measure $(\sigma, S)$ Dual-Box Action + $\Omega(d)$-Block $\mathbb{Z}_2$-Chiral Odd-7-Cycle Holonomy | **UNSEALED (High-Risk)** | Acts on $x \in I$ / $S = 1$ (avoiding $0.474^d$ dilution), preserves $\sigma, S \in \{0,1\}$ (avoiding `p^*`), and enforces unquotiented odd-7-cycle parity across $\Omega(d)$ coordinates (avoiding `35.0` orbit collapse and `3.3981` 1-step slice ceiling). |

### Exact Construction of the Surviving Mutation `E1*` (and Cross-Disciplinary Hooks)
To bypass `(O1)–(O5)` and `Walls 6, 17–18, 20–21`, we replace unweighted torus free energies by a **dual-constraint occupied-core variational / contour bound** coupling `E1` to `E2` and `E3`:

1. **Exact Non-Convex Binary Operator (`E1*-Occ` $\leftrightarrow$ `E2`):**  
   Instead of $e^{-t \sum_u S(u)(S(u)-1)}$ over all $\mathbb{Z}_7^d$ (where $S^* < 1$ breaks the bound), rewrite the exact Lovász identity on the **pass-band** $\mathcal{A}_7^d$ together with the **dual box-compatibility condition on $S = B_d \sigma \in \{0,1\}^{\mathbb{Z}_7^d}$**:
   $$\frac{\vartheta^d}{|I|} - 1 = \mathcal{E}_{\mathrm{act}}(\sigma) = \frac{1}{|I|^2} \sum_{\xi \in \mathcal{A}_7^d} \Phi_7(\xi) |\hat{\sigma}(\xi)|^2, \qquad \text{subject to }\ \sigma(x) = \frac{1}{2^d} \sum_{k \in \{0..6\}^d} (-1)^{\sum_j k_j} S(x-k) \in \{0,1\}.$$
   Notice that **conditioned on $x \in I$** (or summed against $\sigma(x)$ instead of uniform $\mathbf{1}$), every $x \in I$ enforces the exact alternating-sign global parity constraint $\Sigma_{\mathrm{alt}}(S; x) = 2^d$, while every $y \notin I$ with $b(y) \ge 1$ has $\Sigma_{\mathrm{alt}}(S; y) = 0$ and $|\mathrm{Nm}(\tilde{P}^{(1)}(y) - 1)| \ge 1$. On $C_5^d$ ($d$ even), $I_5^{d/2}$ cancels $\mathcal{E}_{\mathrm{act}} = 0$ cleanly because $B_{C_5}^{-1} S \in \{0,1\}$ requires **only single-scale $\pm 2$ shifts** (`uZ_low_frac = 0.333` at $d=4$ vs `0.0276 -> 0.00217` on $C_7$ in `M1`).

2. **Non-Quotiented $\Omega(d)$-Block Odd-7-Cycle Holonomy Transfer (`E1*-Hol` $\leftrightarrow$ `E3/E4`):**  
   In $2^d$-box variables $S_t \in \{0,1\}^{\mathbb{Z}_7^{d-1}}$ along axis $j$, each transverse tube $u \in \mathbb{Z}_7^{d-1}$ satisfies $S_t(u) + S_{t+1}(u) \in \{0,1\}$ (odd-7-cycle hard-core). To defeat **both** the $L=2,4,6$ bipartite bounce $\mu_+^7 + \mu_-^7$ (`3.5^d`) and the `orbit 146` $D_7^{d-1}\rtimes S_{d-1}$ holonomy twist (`35.0` at $d=3$, `Wall 20`) without incurring the $d=5$ single-step ceiling ($367/108 = 3.3981 > \vartheta$), `E1*-Hol` must define an **additive defect functional over $\Omega(d)$ coupled coordinates** (in the Rauzy/quasicrystal internal embedding $\mathbb{R}^{2d}$ of `E3`, where $r_2^d \approx 2.247^d$ amplifies $\mathcal{Z}_d$ sign flips in $B_d^{-1} S$).

### Honest Failure Modes of `E1*` (Why `E1*` Could Still Collapse)
1. **Random-Phase Binary Spoofing:** Just as `UB1-EXP2` showed `99.98%` cancellation in `ZZ * ZZ`, an explicit binary $(\sigma, S)$ configuration at density $3.26^d..3.30^d$ might satisfy $\Sigma_{\mathrm{alt}}(S;x) \in \{0, 2^d\}$ via disordered glass phases (`act_E = O(1)`). No polynomial-size local moment can separate $M \sim 3.30^d$ from $M \sim 3.3177^d$ unless it forbids `act_E = O(1)` at $M = \vartheta^d$ globally.
2. **Lack of Computable $\Omega(d)$-Block Relaxation:** Without an explicit non-conic upper-bounding operator on $S_t \in B_{d-1}(\{0,1\})$ that avoids collapsing to `2D-Plaquette` (`= \vartheta^4` at $d=4$) and stays tractable past $d=3$, `E1*-Hol` remains a conditional structural bridge rather than a closed bound.

---

## 4. Mandatory `C_5 / C_7^c / C_7` Kill-Switches & Pre-Compute Filters

Before any Stage 3 compute or formalization, any proposed `E1*` functional $\Psi_d$ (or submultiplicative $\Phi$) MUST pass **all four** falsifiable kill-switches:

1. **Kill-Switch 1 (`C_5` Exact Calibration):**  
   Evaluated on $C_5^{\boxtimes d}$ ($d = 2, 4$), $\Psi_d$ must evaluate to **$\ge 5^{d/2}$** (zero artificial deficit on the $+2$ lattice $I_5^{d/2}$, reproducing $\Theta(C_5) = \sqrt{5}$ cleanly). **Prune immediately if** $\Psi_d(C_5^d) < 5^{d/2}$ (unsoundness) or $> 5^{d/2}$ with non-zero $+2$-lattice frustration.
2. **Kill-Switch 2 (`W32.3` Chiral Complement Lock on `C_7^c`):**  
   If `E1*` produces a $\boxtimes$-submultiplicative single-letter bound $\Phi$ with $\Phi(C_5) = \sqrt{5}$, then it MUST satisfy $\Phi(C_7^c) \in (2.109916264,\ \sqrt{5}]$ and $\Phi(C_7) < 3.3176672074$, while respecting $\Phi(C_7 \boxtimes C_7^c) \ge 7$ (auditing Kronecker rays from `M4`). **Prune immediately if** $\Phi(C_7^c) \le 2.109916264$ or $> \sqrt{5}$ (as happened to $T_c$ SOS in Wall 18).
3. **Kill-Switch 3 (`d = 4, 5, 6` Non-Dilution & Anti-Glass Check):**  
   Evaluate $\Psi_d$ on the exact `M1/M2` testbed: (i) $d=4$ and $d=5$ `p^*` continuous profiles (must reject or penalize `p^*` via `{0,1}` idempotence deficit `box/M = 0.154..0.188`), (ii) `Bernoulli((\vartheta/7)^d)` (must strictly reject `self_hit_>1 = 1` without $0.474^d$ dilution), and (iii) $d=4, 5, 6$ exact witnesses (`108, 367, 1109`). **Prune immediately if** $\Psi_d^{1/d}$ decays toward $\vartheta(C_7)$ from $d=2 \to 4$ at `H4`'s `2.8x–3.5x/dim` rate, OR fails to exceed `W26` (`3.2588400662`), OR relies on `var_b > var_Bern` (which fails on hyperuniform $B_5$ crystals).
4. **Kill-Switch 4 (`MCMC` / Disordered Hard-Core Adversarial Test at $d=6,7$):**  
   Test whether disordered zero-edge Glauber/SA packings (`M2/UB1-EXP2` regime) already match the bound's predicted free-energy deficit at $O(1)$ rather than $\Omega(d)$ exponential deficit. **Prune immediately if** $\Psi_d$ collapses to $\vartheta^d \cdot (1 - O(1/d))$ on non-crystalline hard-core sets.
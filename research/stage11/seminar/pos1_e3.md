# Stage 1 Opening Position Paper — E3: Cubic Pisot $\mathcal{R}_7$ Rauzy Tile, $\mathbb{R}^{2d}$ Cut-and-Project Discrepancy & Multi-Scale Packing Defect

**Theorist Role:** E3 — Aperiodic Quasicrystals, Cut-and-Project Harmonic Geometry & Pisot Discrepancy Theorist  
**Focus Equivalency:** **E3** (Cubic Pisot $\mathcal{R}_7$ Rauzy Tile & $\mathbb{R}^{2d}$ Cut-and-Project Discrepancy / Multi-Scale Packing Defect) bridging **Doors `UB-1` & `LB`**  
**Certified Corridor (`ShannonC7/`):** $3.258840066218353 \le \Theta(C_7) \le \vartheta(C_7) = \frac{7\cos(\pi/7)}{1+\cos(\pi/7)} < 3.317667207395$ (`Wave26Lower.lean`, `LovaszC7.lean`, `CubicBounds.lean`); complement $2.036699207167477 \le \Theta(C_7^c) \le 1+\sec(\pi/7) \approx 2.109916264$ (`ComplementLower.lean`); $\Theta(C_7 \boxtimes C_7^c) = 7$ (`ContinuousTorusAndCatalytic.lean`).

---

## 0. Direct-Hit Relevance Gate

- **UB-1 Link:** Reformulates zero-edge box packing on $\mathbb{Z}_7^d$ ($S = B_d \sigma \in \{0,1\}^{\mathbb{Z}_7^d}$) as an exact **cubic-Pisot odd-7-cycle parity deconvolution** $\sigma = B_d^{-1} S = w^{\otimes d} * S \in \{0,1\}^{\mathbb{Z}_7^d}$ whose Fourier multiplier expands $\mathcal{Z}_d$-face modes by $r_2^{n_3(\xi)}$ ($r_2 \approx 2.246980$), targeting a strict exponential rate drop $\limsup_{d\to\infty}\alpha(C_7^{\boxtimes d})^{1/d} < \vartheta(C_7)$ once coupled to extensive multi-scale parity discrepancy against the Lovász $\mathcal{A}_d$-cone budget.
- **LB Link:** Replaces Wall-13/14/22 continuous cut-and-project windows (`TCAP_6`, `KQC`) and $\mathbb{F}_7$-linear subspaces (`LinearPrimeCayley.lean`) with **100% discrete phason-defected arithmetic skeletons** at prime $d \in \{7, 11, 13\}$ (using $7^7+1 = 8 \times 113 \times 911$) and **$\ge 3$-port Rauzy phason defects on $B_5(\phi)$ inside `H_705`** to push certified lower bounds past `3.258840066218353` (`d=7 >= 3,904`).

---

## 1. Resolving the Empirical Puzzle (`0.9479^d > 0.8944^d` vs. `continuous_torus7_exact_equivalence`)

A central puzzle in `redteam_r1.md`, `m2_holonomy_and_blocking.json`, and `m3_ultrahigh_d_scaling.json` is how $C_7$'s Lovász covered $2^d$-cube volume fraction $(2\vartheta(C_7)/7)^d \approx 0.947905^d$ (and even Wave 26's certified $(2 \cdot 3.25884/7)^d \approx 0.931097^d$) strictly exceeds $C_5$'s maximal $(2\sqrt{5}/5)^d \approx 0.894427^d$ (`10^{5.93}x` at $d=340$), while $C_7$ simultaneously fractures into two non-edge scales $\{\pm 2, \pm 3\}$ (`58.3% : 41.7%`).

### 1.1 Why `0.9479 > 0.8944` Is NOT a Euclidean Overcrowding Contradiction
We must ruthlessly separate **toral volume** from **capacity obstruction**:
1. By `c7Pow_isIndepSet_iff_pairwiseDisjoint_boxes` and `c7Pow_volume_bound` (`StructuralBounds.lean`), an independent set $I \subseteq \mathbb{Z}_7^d$ is equivalent to pairwise disjoint discrete $2^d$-boxes $x + \{0,1\}^d \pmod 7$, giving only $2^d \alpha(C_7^{\boxtimes d}) \le 7^d \implies \alpha(C_7^{\boxtimes d}) \le 3.5^d = \bar\chi_f(C_7)^d$ (`Wall 3`).
2. By `continuous_torus7_exact_equivalence` (`ContinuousTorusAndCatalytic.lean`), continuous open-2 cube packings in $\mathbb{T}_7^d = (\mathbb{R}/7\mathbb{Z})^d$ have the **exact** same maximum cardinality $\alpha_{\mathrm{open}-2}(\mathbb{T}_7^d) = \alpha(C_7^{\boxtimes d})$ (via coordinatewise $\lfloor x_i \rfloor \in \mathbb{Z}_7$).
3. Crucially, $(2\vartheta(C_7)/7)^d = 0.947905^d < 1$ decays exponentially (`2.87e-11` at $d=340$ for `W26`), and discrete $C_7$ packings **already** cover strictly more volume than $C_5$ at every $d \ge 1$:
   - $d=1$: $6/7 = 0.8571 > 4/5 = 0.8000$;
   - $d=2$: $40/49 = 0.8163 > 20/25 = 0.8000$;
   - $d=4$: $108 \cdot 16 / 2401 = 0.7197 > 0.6400$;
   - $d=5$: $367 \cdot 32 / 16807 = 0.6988 > (2\sqrt{5}/5)^5 = 0.5724$.
   The reason $2\vartheta(C_n)/n = \frac{2\cos(\pi/n)}{1+\cos(\pi/n)} = 1 - O(n^{-2})$ increases from $0.8944$ ($n=5$) to $0.9479$ ($n=7$) is simply that the open-2 step size becomes finer relative to circumference $n$ as $n$ increases. Any naive Euclidean Voronoi cell volume bound (`vol(Vor) >= 2^d`) collapses strictly to $3.5^d$ (`Wall 3`), and naive $3^d$-neighborhood covering multiplicity scales as $(3\vartheta/7)^d \approx 1.4219^d \gg 1$ (exponentially overlapping, matching `M2`'s `mean_b_out = M(3^d-1)/(7^d-M)`).

### 1.2 Exact Cubic Pisot Algebraic Geometry of $C_7$ ($\mathcal{O}_K = \mathbb{Z}[r_2]$)
The true $C_5 \to C_7$ phase break lives not in raw box volume $< 1$, but in the **Galois arithmetic and harmonic deconvolution** of the ring of integers $\mathcal{O}_K = \mathbb{Z}[\zeta_7 + \zeta_7^{-1}]$ of $K = \mathbb{Q}(\cos(2\pi/7))$ (`disc = 49`):
1. **Closed-Neighborhood Spectrum = Cubic Pisot Unit:** The Fourier eigenvalues of the 1D closed-neighborhood operator $I + A_{C_7}$ at frequencies $\xi \in \{0, \pm 1, \pm 2, \pm 3\}$ are $3$ and the three roots of $r^3 - 2r^2 - r + 1 = 0$:
   $$r_2 = 1 + 2\cos\tfrac{2\pi}{7} = \frac{1}{2\cos(3\pi/7)} \approx +2.2469796 > 1,$$
   $$r_1 = r_2^2 - 2r_2 = 1 + 2\cos\tfrac{4\pi}{7} = \frac{1}{2\cos(\pi/7)} \approx +0.5549581,$$
   $$r_3 = 2 + r_2 - r_2^2 = 1 + 2\cos\tfrac{6\pi}{7} = -\frac{1}{2\cos(2\pi/7)} \approx -0.8019377.$$
   Because $|r_1|, |r_3| < 1 < r_2$, **$r_2$ is a cubic Pisot–Vijayaraghavan unit** ($\mathcal{O}_K = \mathbb{Z}[r_2]$).
2. **2D Fractal Rauzy Tile $\mathcal{R}_7 \subset \mathbb{R}^2$ vs. $C_5$'s 1D Interval:** The $3 \times 3$ unimodular ($\det S_{\mathcal{R}} = -1$) primitive substitution matrix
   $$S_{\mathcal{R}} = \begin{pmatrix} 1 & 1 & 1 \\ 1 & 1 & 0 \\ 1 & 0 & 0 \end{pmatrix} \qquad (\sigma_7:\ 0 \mapsto 012,\ 1 \mapsto 01,\ 2 \mapsto 0)$$
   has characteristic polynomial $r^3 - 2r^2 - r + 1 = 0$, dominant eigenvalue $r_2$, right Perron eigenvector $(1, (r_2-1)^{-1}, r_2^{-1}) \approx (1, |r_3|, r_2^{-1})$, and **two** contracting Galois directions $(r_1, r_3)$ of **opposite signs** ($+0.555, -0.802$). Under the Minkowski embedding $\iota: \mathcal{O}_K^d \hookrightarrow \mathbb{R}_{\mathrm{phys}}^d \times \mathbb{R}_{\mathrm{int}}^{2d}$, this forces a **$2d$-dimensional internal space** housing the $d$-fold product of 2D fractal-boundary Rauzy tiles $\mathcal{R}_7^d \subset \mathbb{R}^{2d}$ ($1 < \dim_H(\partial \mathcal{R}_7) < 2$), replacing $C_5$'s 1D Fibonacci interval $\mathcal{R}_5 = [-\phi^{-1}, 1]$.
3. **Totally Ramified Prime Ideal & Lovász Embedding:** Setting $\pi_7 = 3 - r_2 = 4\sin^2(\pi/7)$ gives the Eisenstein polynomial $\pi_7^3 - 7\pi_7^2 + 14\pi_7 - 7 = 0$, so $\mathfrak{p}_7 = (\pi_7)$ satisfies $\mathfrak{p}_7^3 = (7)$ and $\mathcal{O}_K / \mathfrak{p}_7 \cong \mathbb{Z}_7$. Moreover, $\vartheta(C_7^c) = 1 + 2r_1 = 2r_2^2 - 4r_2 + 1 \approx 2.1099163$ satisfies $u^3 - 7u^2 + 7u + 7 = 0$ (also Eisenstein at $7$) and generates $\mathfrak{p}_7$, while $(\vartheta(C_7)) = \mathfrak{p}_7^2$ ($\mathrm{Nm}_{K/\mathbb{Q}}(\vartheta(C_7)) = \lambda_1\lambda_2\lambda_3 = -49$, conjugate $\lambda_3 \approx -11.591794$, `CubicBounds.lean`, `NonPerronBarrier.lean`).
4. **Cyclotomic Norm-1 Box Duality Across Scales $\{\pm 1, \pm 2, \pm 3\}$:** Let $B_d^{(k)} := (I + T_k)^{\otimes d}$ ($T_k f(z) = f(z - k \bmod 7)$) for $k \in \{1, 2, 3\}$. Their 1D Fourier multipliers $\widehat{B_1^{(k)}}(\xi) = 1 + \zeta_7^{k\xi}$ permute the Galois triplet $(r_1^{-1}, |r_3|^{-1}, r_2^{-1}) \approx (1.80194, 1.24698, 0.44504)$ across $\xi \in \{\pm 1, \pm 2, \pm 3\}$ and obey the **exact norm-1 unit law**:
   $$\prod_{k=1}^3 |\widehat{B_1^{(k)}}(\xi)| = 1 \quad (\forall \xi \in \mathbb{Z}_7 \setminus \{0\}), \qquad \prod_{k=1}^3 |\widehat{B_d^{(k)}}(\xi)| = 2^{3 n_0(\xi)}.$$

---

## 2. Adversarial Self-Falsification: Four Naive E3 Routes Refuted on the Blackboard

Before advancing any Stage 3 mechanism, we explicitly falsify four tempting E3 arguments that collapse into `Walls 1–22` or `continuous_torus7_exact_equivalence`:

| Naive E3 Mechanism | Exact Blackboard Counterexample / Wall Regression |
|---|---|
| **R1. Naive Voronoi Volume / Overcrowding on $\mathbb{T}_7^d$** | $(2\vartheta/7)^d = 0.9479^d \to 0 < 1$; covering multiplicity $(3\vartheta/7)^d = 1.4219^d \gg 1$; volume bounds give at best $3.5^d$ (`Wall 3`, `continuous_torus7_exact_equivalence`). |
| **R2. Requiring $I \subset \mathbb{Z}_7^d$ to be a Meyer Set in $\mathbb{R}^d \times \mathbb{R}^{2d}$** | Every $I \subset \mathbb{Z}_7^d$ lifts trivially to $I + 7\mathbb{Z}^d \subset \mathbb{Z}^d \subset \mathcal{O}_K^d$ along the rational Galois diagonal $(m,m,m)$ with zero internal separation (`UB-1` cannot assume a bounded internal window). Conversely, restricting `LB` to a single cut-and-project Bragg window (`TCAP_6 <= 720`) or rational dilation (`circ7m 2` `KQC`, `3/7 -> 4/7` cross-sheet blowup) is closed by `Walls 10, 14, 22`. |
| **R3. 2-Point Plancherel Discrepancy on $(S^{(1)}, S^{(2)}, S^{(3)})$ or $\mathcal{Z}_d$-Fraction** | Any quadratic inequality in $|\widehat{\sigma}(\xi)|^2$ (even mixing $S^{(1)}, S^{(2)}, S^{(3)}$) is a 2-point PSD constraint on autocorrelation $p(z)$ and collapses to $\vartheta(C_7)^d$ (`Wall 20`: `H1–H3`). Furthermore, $|\mathcal{Z}_d|/7^d = 1 - (5/7)^d \to 1$, so forcing Fourier mass onto $\mathcal{Z}_d$ does not obstruct high-$d$ sets (`Bernoulli` already puts $1-(5/7)^d$ there!). |
| **R4. `act_E = O(1)` / Subexponential $\vartheta^d / \mathrm{poly}(d)$ Discrepancy** | By Plancherel on $K_d = (I+r_1 A_{C_7})^{\otimes d}$, $\sum_{\xi \in \mathcal{A}_d} \Phi_7(\xi)|\widehat{\sigma}(\xi)|^2 = M(\vartheta^d - M)$, so $\mathrm{act\_E} = \vartheta^d/M - 1$. At any fixed exponential gap $M = (\vartheta - \varepsilon)^d$, `act_E` grows as $(\vartheta/(\vartheta-\varepsilon))^d$ and `Bernoulli` already matches $\sum_{\mathcal{A}_d} \Phi_7|\widehat{\sigma}|^2 \approx M \vartheta^d$. Thus an `act_E = O(1)` contradiction only rules out $M = \Omega(\vartheta^d)$, never proving $\Theta(C_7) < \vartheta(C_7)$. |

*(Also checked & falsified on $C_7^{\boxtimes 2}$: the claim that every $y \notin I$ leaves at least one void cell in $y+\{0,1\}^d$, i.e., $(B_d^T S)(y) \le 2^d-1$. In `S_2` (`M=10`), $y=(1,2) \notin I$ has all $4$ cells of $y+\{0,1\}^2$ covered by $(0,1), (0,3), (2,2)$ (`(B_2^T S)(1,2) = 4`), immediately refuting naive local void-hole counting.)*

---

## 3. Surviving Proposal I (`E3-UB1`): Cubic-Pisot Odd-7-Cycle Parity Deconvolution & Gabor Void Discrepancy

Once R1–R4 are pruned, **one genuine non-conic, non-quotiented mechanism** emerges from the cubic Pisot embedding and directly fuses **E3 $\leftrightarrow$ E1 $\leftrightarrow$ E2**:

### 3.1 Exact Algebraic Equivalence ($I \in \mathcal{I}(C_7^{\boxtimes d}) \iff$ Zero Odd-7-Cycle Void Parity Discrepancy)
For any binary indicator $\sigma = \mathbf{1}_I \in \{0,1\}^{\mathbb{Z}_7^d}$ and $2^d$-box indicator $S = B_d^{(1)} \sigma$, oddness of $n=7$ makes $B_1^{(1)} = I + T_1$ globally invertible with **anti-periodic odd-7-cycle Green's function** $w(t) = \frac{1}{2}(-1)^{t \bmod 7}$ ($t \in \{0,\dots,6\}$):
$$\sigma = (B_d^{(1)})^{-1} S = w^{\otimes d} * S, \qquad \widehat{w}(\xi) = \frac{1}{1+\zeta_7^\xi}, \qquad |\widehat{w}(\xi)| = \begin{cases} 1/2 & \xi = 0, \\ r_1 \approx 0.55496 & \xi = \pm 1, \\ |r_3| \approx 0.80194 & \xi = \pm 2, \\ \mathbf{r_2 \approx 2.24698 > 1} & \xi = \pm 3 \in \mathcal{Z}_1. \end{cases}$$
Define the **odd-7-cycle seam checkerboard** $\chi_x(y) := \prod_{j=1}^d (-1)^{(x_j - y_j) \bmod 7} \in \{\pm 1\}$ centered at $x \in \mathbb{Z}_7^d$ (with parity discontinuity $+1 \leftrightarrow +1$ across every seam $y_j \equiv x_j \pmod 7$). Since $\sum_{y \in \mathbb{Z}_7^d} \chi_x(y) = 1^d = 1$, writing the void indicator as $V := \mathbf{1} - S \in \{0,1\}^{\mathbb{Z}_7^d}$ yields the **exact integer discrepancy law**:
$$I \in \mathcal{I}(C_7^{\boxtimes d}) \iff S \in \{0,1\}^{\mathbb{Z}_7^d} \ \text{ AND }\ H_S(x) := \sum_{y \in \mathbb{Z}_7^d} S(y)\chi_x(y) \in \{0, 2^d\} \ \forall x \in \mathbb{Z}_7^d$$
$$\iff V \in \{0,1\}^{\mathbb{Z}_7^d} \ \text{ AND }\ H_V(x) := \sum_{y \in \mathbb{Z}_7^d} V(y)\chi_x(y) = \begin{cases} 1 - 2^d & x \in I, \\ \mathbf{+1} & x \notin I. \end{cases}$$

### 3.2 Structural Contrast ($C_5$ vs. $C_7$) & Why This Escapes `Walls 1–21`
1. **Unitary $C_5$ Crystal vs. $r_2^d$ Pisot Amplification on $\mathcal{Z}_d$:**
   - On $C_5^{\boxtimes 2}$, the crystal $I_5 = \langle (1,2) \rangle$ lives purely on dual modes $(\pm 1, \mp 2)$ where $|\widehat{B_2}(\xi)| = \phi \cdot \phi^{-1} = \mathbf{1}$ (isometric deconvolution, `L_box = 2.7e-15` in `M1`, `b1_fragile = 0` in `M2`), and its void $V = I_5 + (0,2)$ satisfies $H_V(x) \in \{+1, -3\}$ identically with zero spectral tension.
   - On $C_7^{\boxtimes d}$, **every $\mathcal{Z}_d$-face mode** ($\xi_j = \pm 3$, where Lovász `Phi_7(\xi) = 0`) carries the **Pisot expansion factor $|\widehat{\chi_0}(\xi)| = (2r_2)^{n_3(\xi)} \cdots \le (2r_2)^d \approx 4.494^d$** under $(B_d^{(1)})^{-1}$ (`r_2^340 = 10^{119.5}` in `M3`).
   - Meanwhile, on `Bernoulli((c/7)^d)` at $c = 3.30$, Lovász weighted energy $\mathbb{E}[\langle \sigma, K_d \sigma \rangle] \approx M + M^2/\vartheta^d$ hides edges behind $r_1^k$ decay, whereas unweighted box collisions $\mathbb{E}[\sum_z S(z)(S(z)-1)] \approx (4c^2/7)^d \approx 6.223^d \gg M$ (`1.886^d` per particle!) blow up exponentially, violating $H_S(x) \in \{0, 2^d\}$ by $\sim r_2^{d/2}\sqrt{2^d M}$.
2. **How It Escapes `Walls 1, 6, 17, 18, 20, 21`:**
   - **Non-quotiented & Non-bipartite (`Wall 20`):** Unlike `H1–H4`, 2-arc non-backtracking walks (`10.50` via $L=4,6$), and $D_7^{d-1}\rtimes S_{d-1}$ period-7 orbit LPs (`35.0`), $\chi_x(y)$ depends on the **non-quotiented mod-7 wrap orientation** of all $d$ coordinates simultaneously (ceasing to exist on even $C_6$!).
   - **Acts Strictly Inside $\mathcal{Z}_d$ (`Wall 21`):** `HBCU` Eq. (4) (`UB1-EXP2`) projected $\widehat{u_{\mathcal{Z}}} * \widehat{u_{\mathcal{Z}}}$ onto $\mathcal{A}_d$ weighted by $\Phi_7$ (missing $\mathcal{Z}_d$ directly), showing `R_constr ~ 0.35^d`. By contrast, $H_V(x)$ and $(B_d^{(1)})^{-1} S$ weight $\mathcal{Z}_d$ by $r_2^{n_3(\xi)}$—directly probing the exact regime where `M1` (`box/M = 0.154 -> 0.188` at $d=4\to 5$, `25.5%` defect leaking to $\mathcal{A}_d$, `uZ_low_frac -> 0.00217`) and `UB1-EXP2` Part 2 (`0.211 -> 0.462`) showed `p^*` cannot quantize to $\{0,1\}$!
3. **Honest Gap & Cross-Field Fusion Target (`E3` $\leftrightarrow$ `E1` $\leftrightarrow$ `E2`):**
   Because every true independent set $I$ automatically satisfies $H_V(x) \in \{1, 1-2^d\}$, $H_V$ alone is an exact characterization, **not yet an upper bound**. Closing `UB-1` via `E3-UB1` requires proving an **extensive ($\Omega(d)$ rate) incompatibility inequality** coupling:
   - (a) Void contour geometry $V = 1 - S \in \{0,1\}^{\mathbb{Z}_7^d}$ (**E1** zero-$T$ Pirogov–Sinai contours constrained by $H_V(x) = +1$ at all $x \notin I$ and $H_V(x) = 1 - 2^d$ at $x \in I$),
   - (b) $\{0,1\}$ idempotence $\sigma^2 = \sigma, S^2 = S$ (**E2** non-perturbative $(\sigma, S)$ uncertainty) weighted by the Pisot deconvolution spectrum $r_2^{n_3(\xi)}$ on $\mathcal{Z}_d$, and
   - (c) The $\mathcal{A}_d$-cone conservation $\sum_{\xi \in \mathcal{A}_d} \Phi_7(\xi) |\widehat{\sigma}(\xi)|^2 = M(\vartheta^d - M)$ at $M = e^{-\eta d}\vartheta^d$.

---

## 4. Surviving Proposal II (`E3-LB`): Discrete Prime-$d \ge 7$ Phason-Defected Quasi-Lattices & Multi-Port `H_705` Rauzy Defects

To escape `Walls 5, 10, 13, 14, 22` and `LinearPrimeCayley.lean` ($\Theta_{\mathrm{lin}}(C_7^c) = 7^{1/3} < 2$, linear $\mathbb{F}_7$-subspaces strictly sub-frontier on $C_7$) on Door `LB`, E3 must stay **100% discrete inside $\mathbb{Z}_7^d$** (preserving the full $1.9072\times$ discrete $\pm 3$ gain `-0.80194` vs `-0.42048` and avoiding `circ7m 2`'s `3/7 -> 4/7` collision blowup):

1. **Path `E3-LB1` (Prime-$d \in \{7, 11, 13\}$ Phason-Defected Arithmetic Skeletons):**
   At composite $d=6=2\cdot 3$, $7^6 \pm 1$ splits across subfields (`Wall 13`). At prime $d=7$, $7^7 + 1 = 8 \times 113 \times 911$ ($\Phi_{14}(7) = 113 \times 911 = 102{,}943$, both primes $\equiv 1 \pmod{14}$). Rather than a rigid rank-1 Korobov lattice (which stalls at `3,670` via wrap collisions) or a coordinate-aligned `3+4` template (`Wall 22`), generate discrete skeletons via **trace-nonlinear syndrome windows** $H(x) + Q_{\mathrm{quad}}(x) \in W_{\mathcal{R}} \subset \mathbb{F}_7^4$ (over $\mathbb{F}_{7^d}$, $d \in \{7, 11, 13\}$, mixing all $d$ coordinates irreducibly) or index-$226$ / $208$ arithmetic bases repaired by **deliberate $(\pm 2, \pm 3)$ Rauzy phason shifts** (analogous to `B_5` turning $382 \to 367$ at $d=5$ on $7^5+1 = 44 \times 382$), executed inside bit-sliced `XOR+POPCOUNT mod Z/256Z` + `k <= 8` superfluid tabu.
2. **Path `E3-LB2` ($\ge 3$-Port $B_5(\phi)$ Rauzy-Phason Catalysis Inside `H_705`):**
   `M2` shows all four 367-crystals (`S5, X_tandon, C367_B, WIT_CAL5`) sit on $B_5(\phi)$ with uniform shell histograms (`{0:266..272, 1:512..525, 2:528..529, 3:516..523}`) and distinct `sum_mod256` fingerprints (`120, 228, 44, 164`), while `Wall 22` closed 2-port `(B,H,V,X)` co-design outside `H_705`. Exploiting **$\ge 3$-port phason-shifted sub-alphabets** inside `H_705` (preserving shared-$S_1$ zero-$F$ orthogonality via coherent $B_5(\phi)$ translates differing by minimal $(\pm 2, \pm 3)$ phason flips) directly targets `S3b`'s catalytic decay (`3.25884 -> 3.25882679` in `M3`).

---

## 5. Falsifiable Kill-Switches & Cross-Disciplinary Calibration (`C_5 / C_7^c / C_7`)

| Check / Diagnostic | Pass Criterion | Immediate Kill-Switch (Prune Without Mercy) |
|---|---|---|
| **KS-1 ($C_5$ Boundary Sharpness)** | `H_V(x) in {1, 1-2^d}`, `L_box = 0`, unitary $|\widehat{B_d}| = 1$ on $I_5^{d/2}$. | Prune any E3-UB1 inequality that predicts nonzero packing defect on $I_5^{d/2}$ ($d$ even) or yields $< 3.25884007$ on $C_7$. |
| **KS-2 (`W32.3` & $C_7 \boxtimes C_7^c$ Consistency)** | If lifted to a universal functional $\Phi$, $\Phi(C_5)=\sqrt{5}$, $\Phi(C_7^c)\in(2.109916,\sqrt{5}]$, $\Phi(G\boxtimes H)\le\Phi(G)\Phi(H)$. | Prune immediately if any claimed E3 submultiplicative functional violates `W32.3` on $C_7^c$ or breaks on $C_7 \boxtimes C_7^c = 7$. |
| **KS-3 (E3-UB1 Extensive $\mathcal{Z}_d$ Parity Discrepancy)** | On $d=4..7$, near-binary flows at $c = 3.29..3.3177$ incur $\Omega(M)$ extensive `(H_V, S)` discrepancy coupled to $\mathcal{A}_d$-cone conservation, **strictly separating** them from `Bernoulli` + $o(d)$ edge repair and `W26` (`3.25884`). | **Kill E3-UB1 immediately** if `p^*` + phase-tuned binary sets at $c = \vartheta$ or repaired `Bernoulli` at $c=3.30$ can match the proposed $H_V$ / $\mathcal{Z}_d$-Pisot bound with $o(1)$ per-particle defect as $d$ grows ($d=4 \to 7$). |
| **KS-4 (E3-LB Prime-$d \ge 7$ & Phason Catalysis)** | Discrete phason-defected skeletons at $d=7$ ($7^7+1 = 8 \cdot 113 \cdot 911$) clear `> 3,686` toward `>= 3,904` (or `> 440,244` at $d=11$, or multi-port `H_705` rate `> 3.258840066218353`) with zero edges verified standalone. | **Kill E3-LB1** if `<= 60s` CPU algebraic pre-screen + `10^9` `XOR+POPCOUNT` moves stall `<= 3,686` at $d=7$; **kill E3-LB2** if `Vec16`/`H_705` 3-port phason splits suffer `F`-loss dropping tower rate `<= 3.25884007`. |

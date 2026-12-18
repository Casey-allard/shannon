# Stage 15 — Round 1 Position Paper: Asymptotic $d \to \infty$ Lower Bounds & $\Theta(C_7) = \vartheta(C_7)$ (`lb-asymp`)

**Author:** `@lb-asymp`  
**Direct-Hit Relevance Gate (`Rule #2`):** Proving exact exponential rate ceilings across continuous $\mathbb{T}_7^d$ packings, Lovász-eigenbasis rounding/alteration, catalytic `C_7 ⊠ C_7^c` schemes, and 1RSB/cavity thresholds either yields an explicit growing-dimension ($d \to \infty$) construction clearing `Wave26` (`3.2588400662`) or rigorously demonstrates why probabilistic/catalytic/finite-block methods lock below $\vartheta(C_7)$ (`3.3176672074`) and isolates the exact algebraic dual-spectrum requirement for $\Theta(C_7) = \vartheta(C_7)$.

**Certified Baseline & Read-Only Anchors:**
- `3.258840066218353 <= Theta(C_7) <= lovaszThetaC7 = 7*cos(pi/7)/(1+cos(pi/7)) ≈ 3.317667207395` ([`Wave26Lower.lean`](file:///home/callard/shannon/ShannonC7/Wave26Lower.lean), [`LovaszC7.lean`](file:///home/callard/shannon/ShannonC7/LovaszC7.lean)).
- `c7_lovasz_unattainable` (`alpha_d^{1/d} < vartheta` for all $d \ge 1$), `non_perron` (`|\beta| \approx 11.5918 > \vartheta`, [`NonPerronBarrier.lean`](file:///home/callard/shannon/ShannonC7/NonPerronBarrier.lean)), `continuous_torus7_exact_equivalence`, `c7_prod_compl_shannonCapacity_eq_seven` ($\Theta(C_7 \boxtimes C_7^c) = 7$, [`ContinuousTorusAndCatalytic.lean`](file:///home/callard/shannon/ShannonC7/ContinuousTorusAndCatalytic.lean)), and [`Stage14LB.lean`](file:///home/callard/shannon/research/02_discovery_stages/stage14/lean_proto/Stage14LB.lean).

---

## 1. Asymptotic Mechanism A1: Continuous $\mathbb{T}_7^d$ Packings, Lovász-Umbrella Rounding & Multi-Stage Alteration / Nibble

### 1.1 Exact Continuous Torus $\mathbb{T}_7^d$ Sphere-Packing / Klartag / CJMS Analog
By `continuous_torus7_exact_equivalence`, $\alpha(C_7^{\boxtimes d})$ equals the maximum cardinality of an open-2 $\ell_\infty$-cube packing in $\mathbb{T}_7^d = (\mathbb{R}/7\mathbb{Z})^d$: packing translates of $K = (-1,1)^d$ ($\mathrm{Vol}(K) = 2^d$) inside $\mathrm{Vol}(\mathbb{T}_7^d) = 7^d$ so no two centers have difference in $K - K = (-2, 2)^d$ ($\mathrm{Vol}(K-K) = 4^d$). The required packing density is:
$$\Delta_{\mathrm{W26}}(d) = \left(\frac{2 \cdot 3.2588400662}{7}\right)^d = \mathbf{0.931097^d}, \qquad \Delta_{\vartheta}(d) = \left(\frac{2 \cdot \vartheta(C_7)}{7}\right)^d = \mathbf{0.947905^d}.$$
- **Saturated Greedy & 1-Stage Poisson Alteration:** $|S| \ge \frac{7^d}{4^d} = \mathbf{1.75^d}$ ($\Delta = 2^{-d}$); Poisson pair-deletion ($\lambda = 4^{-d}$) gives $\frac{1}{2}(7/4)^d$ and isolated-point retention gives $\frac{1}{e}(7/4)^d$.
- **Minkowski–Hlawka ($\Delta \ge 2 \zeta(d) 2^{-d}$) & Klartag (2025) / CJMS-2023 ($\Delta = \Theta(d \ln d) 2^{-d}$):** For two uniform shifts $z \in (-2,2)^d$, the overlap volume ratio $\prod_{i=1}^d (1 - |z_i|/4)$ has geometric mean $\exp\!\big(\frac{1}{2}\int_0^2 \ln(1 - u/4)\,du\big) = \frac{2}{e} \approx 0.735759 < 1$, enabling low-codegree Poisson nibble up to degree $D \le (e/2)^{cd}$ ($\ln D = \Theta(d)$) and Klartag-type density $\Delta = \Theta(d \ln d) 2^{-d}$. However, converting back to cardinality gives:
  $$|S| = \Delta \cdot \left(\frac{7}{2}\right)^d = \Theta(d \ln d) \cdot \left(\frac{7}{4}\right)^d = \Theta(d \ln d) \cdot \mathbf{1.75^d},$$
  losing by $(3.25884 / 1.75)^d = \mathbf{1.86219^d}$ against `Wave26` because generic difference-body packings pay $4^d$ unaligned cube volume instead of discrete $3^d$ lattice neighbors.

### 1.2 Exact Lovász-Umbrella / Eigenbasis Rounding, Nibble & Multi-Stage Corridor Theorems
On discrete $C_7^{\boxtimes d}$ ($N = 7^d$, $\Delta = 3^d - 1$), Lovász's optimal representations are:
1. **3D Umbrella of $C_7^c$ ($G_{3\mathrm{D}}$, rank $3$, modes $\{0, \pm 3\}$):** $v_k = (\sin\alpha\cos\frac{6\pi k}{7}, \sin\alpha\sin\frac{6\pi k}{7}, \cos\alpha)$ with $\cos^2\alpha = \frac{\vartheta}{7} \approx 0.47395246$. Tensor vectors $v_x = \bigotimes_{r=1}^d v_{x_r} \in \mathbb{R}^{3^d}$ have eigenvalues $[3.317667, 1.841166^{\times 2}, 0^{\times 4}]$ in 1D, satisfy **$\langle v_x, v_y\rangle = 0$ on ALL edges** of $C_7^{\boxtimes d}$, and $\langle v_x, v_y\rangle = \prod_r G_{3\mathrm{D}}(x_r, y_r) \ge (\vartheta/7)^d > 0$ on non-edges ($0.801938$ at $|x_r-y_r|=2$, $0.356896$ at $|x_r-y_r|=3$).
2. **5D Orthonormal Rep of $C_7$ ($G_{5\mathrm{D}}$, rank $5$, modes $\{0, \pm 1, \pm 2\}$):** $u_x = \bigotimes u_{x_r}$ has eigenvalues $[2.109916, 1.692021^{\times 2}, 0.753020^{\times 2}, 0^{\times 2}]$, $\langle u_x, u_y\rangle = 0$ on non-edges, and $(2\cos\frac{\pi}{7})^{-h} = 0.554958^h$ on Hamming-$h$ edges.
3. **Orthogonal-to-Handle KMS Shift ($w_x \perp c_3^{\otimes d}$):** $\langle w_x, w_y\rangle = -\frac{(\vartheta/7)^d}{1 - (\vartheta/7)^d} \approx -0.473952^d$ on all edges ($\chi_v(C_7^{\boxtimes d}) = \vartheta(C_7^c)^d \approx 2.109916^d$).

**Computed Exact Hyperplane Rounding & Nibble Rates:**
- **Zero-Edge Gaussian Rounding ($\mathbb{E}[|E(S_t)|] < 1/2$):** $p < (21)^{-d/2} \implies |I| \approx (7/3)^{d/2} = \mathbf{1.527525^d}$.
- **1D Coordinatewise $G_{3\mathrm{D}}$ Threshold + Edge Deletion (MC `50,000` trials):** `1.7479^d` (vs naive 1D Bernoulli `7/4 = 1.7500^d`).
- **1-Stage Edge Alteration / Isolated-Vertex $G_{3\mathrm{D}}$ Rounding / KMS / $G_{5\mathrm{D}}$ Rounding:** All cap at base **$7/3 = \mathbf{2.333333^d}$** ($\frac{1}{2}(7/3)^d$ for alteration, $\frac{1}{e}(7/3)^d$ for isolated retention; on $G_{5\mathrm{D}}$, bulk edges at $h \approx 2d/3$ have $\rho = 0.555^{2d/3} \to 0$; in KMS, $2/\chi_v = 2 \cdot 2.1099^{-d} \to 0$).
- **Multi-Stage Frankl–Rödl Nibble & Random Greedy (`C_7^3..5` Verified):** Direct simulation gives `d=3` nibble mean `27.28` (`max=29 < 33`), `d=4` nibble mean `80.92` (`max=85 < 108`); random greedy on `d=1..5` tracks `3.000, 3.000, 3.000, 2.979, 2.996` per dim—tracking $(d \ln 3)^{1/d} (7/3)$ (`3.28` at $d=5$ only from subexponential $(d\ln 3)^{1/d}$) before decaying asymptotically to **$O(d) \cdot (7/3)^d = O(d) \cdot \mathbf{2.3333^d}$**.
- **Lovász-Potential & Min-Overlap Greedy (`d=3..5` Verified):** Picking unblocked vertices maximizing $\sum_{y \in I} G_{3\mathrm{D}}^{\otimes d}(x-y)$ OR minimizing newly blocked neighborhood size locks identically onto the product grid $\{0,2,4\}^d$ (`27, 81, 243`, rate **$\mathbf{3.0000} < 3.25884$**).

**Two Theorems Explaining Why Multi-Stage Lovász-Corridor Alteration + Dependent Rounding Cannot Reach `3.26+` Without Algebraic Structure:**
1. **Theorem A1-1 ($K_{2^d}$-Clique Bulk-Covariance No-Go):** For *any* stationary unit-variance random field $\{Z_x\}_{x \in \mathbb{Z}_7^d}$ with covariance $C(x-y)$, restricting to any $K_{2^d}$ clique $\{0,1\}^d$ gives:
   $$0 \le 2^{-2d}\mathbf{1}_{\{0,1\}^d}^T C \mathbf{1}_{\{0,1\}^d} = 2^{-d} + \sum_{h=1}^d \frac{\binom{d}{h}}{2^d} \bar{C}(h).$$
   Since $\sum_{h \le 0.1 d} \binom{d}{h} 2^{-d} \le e^{-0.36 d}$, bulk clique edges ($h \approx d/2$) cannot have negative correlation $\bar{C}(h) \le -\delta$ for $\delta > 2 e^{-0.36 d}$. Hence any thresholded corridor $S_t = \{Z_x > t\}$ retains $\mathbb{P}(x,y \in S_t) \ge (1-o(1))p^2$ on bulk edges ($h_{\mathrm{typ}} \ge d/2$).
2. **Theorem A1-2 (Lovász-Corridor Degree-Cancellation):** For *any* corridor $X \subseteq \mathbb{Z}_7^d$ of size $|X| = c^d$, applying $\mathbf{1}_X^T M_1^{\otimes d} \mathbf{1}_X \ge |X|^2/\vartheta^d$ ($M_1 = I + \frac{1}{2\cos(\pi/7)} A_{C_7}$) forces $\sum_{h=1}^d \bar{d}_h(G_X)(2\cos\frac{\pi}{7})^{-h} \ge (c/\vartheta)^d - 1$. Extracting an independent set via *any* alteration or Frankl–Rödl/CJMS nibble ($\alpha_{\mathrm{nibble}}(G_X) \le O(d)|X|/\bar{d}(G_X)$) cancels $c^d$ identically:
   $$\alpha_{\mathrm{nibble}}(G_X) \le O(d)\left(\frac{\vartheta}{(2\cos\frac{\pi}{7})^\beta}\right)^d, \qquad \beta = \frac{h_{\mathrm{typ}}}{d},$$
   yielding **$\mathbf{2.240473^d}$** at $\beta = 2/3$ (`G_3D` bulk), **$\mathbf{2.471513^d}$** at $\beta = 1/2$ (`K_{2^d}` bulk), and requiring $\beta \le \mathbf{0.030382}$ (`Wall 26`) while avoiding the $h = o(d/\ln d)$ zero-gain regime (`Theorem E3-2A`, where $\Delta = e^{o(d)}$ gives no exponential gain over $|X|$ itself).

---

## 2. Asymptotic Mechanism A2: Catalytic `Theta(C_7 ⊠ C_7^c) = 7` & Continuous $\mathbb{T}_7^d$ Flows

1. **Exact Catalytic Ceiling on $\Theta(C_7 \boxtimes C_7^c) = 7$ (`ContinuousTorusAndCatalytic.lean`):**
   - For *every* pair of graphs $G, H$, summing independent-set slice weights over any fractional clique cover of $H$ proves $\alpha(G \boxtimes H) \le \alpha(G) \cdot \bar{\chi}_f(H)$.
   - Since $\omega(C_7^c) = 3 \implies \bar{\chi}_f(C_7^c) = 7/3$, plugging $G = C_7^{\boxtimes d}$, $H = (C_7^c)^{\boxtimes d}$ into $\alpha((C_7 \boxtimes C_7^c)^{\boxtimes d}) = 7^d$ yields only $\alpha(C_7^{\boxtimes d}) \ge \frac{7^d}{(7/3)^d} = \mathbf{3^d}$!
   - Using $r = o(d)$ catalyst copies of $C_7^c$ bounds $\alpha(C_7^{\boxtimes d}) \ge 3^{-r} \alpha(C_7^{\boxtimes d} \boxtimes (C_7^c)^{\boxtimes r}) \le \alpha(C_7^{\boxtimes d}) \cdot 3^{o(d)}$ (at most $e^{o(d)}$ subexponential factor—zero asymptotic rate gain!).
   - Furthermore, $\Theta(G \boxtimes H) \ge \Theta(G)\Theta(H)$ runs *against* lower bounds: $\Theta(C_7 \boxtimes C_7^c) = 7$ yields $\Theta(C_7) \le 7/\Theta(C_7^c) \approx 3.437$, never $\Theta(C_7) \ge 7/\vartheta(C_7^c)$ without first proving $\Theta(C_7 \boxtimes C_7^c) = \Theta(C_7)\Theta(C_7^c)$ (false for general graphs by Alon 1998 and equivalent to resolving `W32.3`).
2. **Continuous $\mathbb{T}_7^d$ Shear Flows & Substitution Limits:**
   - By `continuous_torus7_exact_equivalence`, `floor` maps every `Torus7Packing` bijectively to $C_7^{\boxtimes d}$ (`Wall 26 K-NG1`: sub-unit shifts gain zero); rational linear shears suffer `Wall 25` $\gcd(\det,7)=1$ Moiré or $|L|\vartheta(Q_L)=\vartheta^d$ condensation; generic irrational Kronecker flows $t v \bmod 7$ intersect $(-2,2)^d$ at Minkowski/Dirichlet recurrence $\le O((7/4)^d) = 1.75^d$ unless aligned to a rank-1 Korobov line (`Wall 13`).
   - By `NonPerronBarrier.lean`, any fixed-$d_0$ `SepFamily` / `S3b` finite-matrix substitution limit has Perron eigenvalue strictly below $\vartheta(C_7)^{d_0}$ (`|\beta| \approx 11.5918 > \vartheta`).
   - **Surviving Continuous-to-Discrete Bridge:** Only a growing-dimension ($d = m + r \to \infty$) nonlinear shear $u \mapsto (u, \lfloor \phi_d(u)\rfloor \bmod 7)$ embeds via `FiberGaugeCode` (`Stage14LB.lean`)—unifying A2 with `@lb-nonlin`'s algebraic phase maps `(u, A u + Q(u))`.

---

## 3. Asymptotic Mechanism A3: 1RSB / Cavity Thresholds & Proof-Roadmap for $\Theta(C_7) = \vartheta(C_7)$

### 3.1 Computed Moment, Bethe/Kikuchi RS/1RSB & Planted Cavity Thresholds
1. **Random $3^d$-Regular Bethe 1RSB / First-and-Second Moment:**
   $M_d \sim \frac{\ln\Delta}{\Delta} 7^d$ (`SHP` dynamic clustering) and $M_{\mathrm{1RSB}} \sim \frac{2\ln\Delta}{\Delta} 7^d$ (`condensation`), both giving exponential base **$c_{\mathrm{Bethe}} = \mathbf{7/3 = 2.333333}$**.
2. **Exact $K_{2^d}$-Hyperedge Factor-Graph Bethe RS (`s_RS(rho) = 0`):**
   Setting $\rho = \frac{\psi}{1 + 2^d \psi} = (c/7)^d$ on $N=7^d$ hyperedges of size $k=2^d$ gives $s_{\mathrm{RS}}(\rho) = -\rho\ln\rho + \rho - \frac{1}{2} 4^d \rho^2 + O(4^d\rho^3)$, vanishing at **$c_{\mathrm{RS}}^{\mathrm{box}} = \mathbf{7/4 = 1.750000}$** (`4^d/3^d` edge overcount; numerical exact `d=1..20`: `3.49 -> 3.291 -> 3.088 -> 2.786 -> 2.397 -> 2.118 -> 1.75`). Kikuchi pair-deduplication (`4^d -> 3^d`) restores **$c_{\mathrm{RS}}^{\mathrm{Kikuchi}} = \mathbf{7/3 = 2.333333}$**.
3. **Random Linear $[d,m]_7$ & Random Quadratic $A u + Q(u)$ First-Moment Threshold:**
   Expected colliding pairs/directions scale as $\frac{1}{2} 7^{2m-d} 3^d$ (quadratic) or $\frac{1}{2} 3^d 7^{m-d}$ (linear), giving threshold **$c_{\mathrm{rand}} = \mathbf{7/3 = 2.333333}$**. At `Wave26` ($3.25884$) or $\vartheta$ ($3.31767$), conflicts explode as **$(3c/7)^d = \mathbf{1.396646^d}$** to **$\mathbf{1.421857^d}$**.
4. **Exact $d=2$ Enumeration & Planted Cavity Blocking Histograms (`d=4, 5, 6` Seeds):**
   - Exact $d=2$ independence polynomial: `[1, 49, 980, 10388, 63553, 229908, 486668, 576856, 346381, 81095, 980]` (`total = 1,796,859`; at $k=10$, $\Sigma_1 = 0.34438$ comes solely from $980$ orbit translates).
   - Planted cavity external-site blocking counts ($k(y) = |N(y) \cap I|$ for $y \notin I$) on certified seeds:
     - `d=4` ($M=108$): `mean_k_out = 3.768`, `k in [1, 9]`, `frac(k==1) = 0.0026` (`6 / 2,293`), `frac(S==1) = 71.97%`.
     - `d=5` ($M=367$): `mean_k_out = 5.402`, `k in [1, 10]`, **`frac(k==1) = 0.0004` (`7 / 16,440`)**, `frac(S==1) = 69.88%`.
     - `d=6` ($M=1109$): `mean_k_out = 6.928`, `k in [1, 21]`, `frac(k==1) = 0.0053` (`620 / 116,540`), `frac(S==1) = 60.33%`.
   - At any $c \in [3.25884, \vartheta]$, mean blocking multiplicity $\bar{k} = (3c/7)^d \in [1.3966^d, 1.4219^d] \to \infty$ locks packings inside a **Frozen 1RSB Glass** (`0` local cavity entropy, empty overlap gap $q \in (0.03, 0.35)$ per `Wall 26`).

### 3.2 Proof-Roadmap: Why $\Theta(C_7) = \vartheta(C_7)$ Strictly Requires an Algebraic $d \to \infty$ Family
- **Verdict on A3:** Planted/cavity/probabilistic entropy **locks strictly below $\vartheta(C_7)$** (`1.75`–`2.3333` for random/Bethe/Kikuchi/linear/quadratic ensembles; `~3.259` for frozen 1RSB glass basins), while quadratic $\mathcal{Z}_d$ feasibility (`c_stat^quad = vartheta`) fails $\{0,1\}$ realizability (`Theorem 3.1`). Together with `c7_lovasz_unattainable` and `NonPerronBarrier.lean`, **proving $\Theta(C_7) = \vartheta(C_7)$ strictly requires a deterministic, growing-dimension ($d \to \infty$) algebraic / Fourier-stealthy construction** achieving $e^{-o(d)}$ fractional loss relative to $\vartheta^d$.
- **Exact Dual-Spectrum Condition for Linear/Algebraic Codes (`Phi_1 = [1.0, 0.80193774, 0.35689587, 0.0]`):**
  By Poisson summation, any linear code $L_d \le \mathbb{F}_7^d$ of size $c^d$ (`c < vartheta`) satisfies $B_{\mathrm{bad}}(L_d) = \emptyset$ iff:
  $$\sum_{\xi \in L_d^\perp \setminus \{0\}} \Phi(\xi) = \left(\frac{\vartheta}{c}\right)^d - 1, \qquad \Phi(\xi) = \prod_{j=1}^d \Phi_1(\xi_j),$$
  forcing $L_d^\perp$ (of size $(7/c)^d$) to concentrate exponentially more mass in the $(5/7)^d$ $\pm 3$-free dual slice than a random code as $c \to \vartheta$ (e.g. subexponential dual deficiency at $c = \vartheta e^{-o(1)}$), OR (with `@lb-nonlin`) algebraic switching over a small $B_{\mathrm{bad}}(L_d)$ without collapsing into `Gate LB-1`'s rank-2 quotient.

---

## 4. Proposed Stage 3 Protocol (`Gate ASYMP-1` — <= 3 Min CPU Only)

We **strictly veto** random greedy, Gaussian rounding, continuous $\mathbb{T}_7^d$ Poisson/Klartag, and `C_7 ⊠ C_7^c` catalytic searches (all proved $\le 2.3333^d$ or $\le 3^d$ above). We propose **one lightweight (`<= 3 min` CPU) Stage 3 diagnostic + algebraic dual-concentration screen**:
1. **Part A (`d = 4..8, 20` Cavity Freezing & $\mathcal{A}_d$-Leakage Scaling):** Compute `frac(k==1)`, blocking histogram $k(y)$, and $\mathcal{A}_d$-energy $\sum_{\xi \in \mathcal{A}_d} P(\xi)\Phi(\xi)$ across all certified witnesses (`d=4..8, 20`) to verify whether $d=20$ remains frozen at `frac(k==1) < 1%` or exhibits sub-exponential relaxation.
2. **Part B (Algebraic Dual-Slice Linear/Trace-Code Screen at `d = 7..23`):** Test explicit non-random dual codes $L_d^\perp \subset \mathbb{F}_7^d$ (subfield subcodes over $\mathbb{F}_{7^m}$, cyclic/Reed–Muller/trace evaluations whose dual support suppresses $\pm 3$ coordinates) measuring exact `|B_bad(L_d)|` and $\sum_{\xi \in L_d^\perp \setminus \{0\}} \Phi(\xi)$ at rates $c \in (3.25884, \vartheta)$.
   - **Hard Kill-Switch (`ASYMP-1`):** If Part B finds `0` algebraic codes with `|B_bad| = 0` at $c > 3.25884$ (or any `|B_bad| >= 1` code collapses under `K <= 7` quotient switching as in `Gate LB-1`), **PRUNE algebraic linear-dual screens and keep `lb-asymp` compute at `0` hours** pending a non-linear/non-quotient algebraic construction (`lb-nonlin`).

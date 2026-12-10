# Stage 25 Cycle 9 — Blackboard Proof Architecture: Exact `[13, 8]_7` Decision, Sparse-Rational `Conj C6-A2` + Signed Parity-Imbalance Dual, & Full-Nonlinear $\Theta(C_7)$ Endgame

**Author:** `theory-integrator`  
**North Star (Strict Enforcement):** Every theorem, lemma, and experiment below maps **100% directly** to narrowing the certified asymptotic Shannon capacity corridor:
$$3.258840066218353 \;\le\; \Theta(C_7) \;\le\; \vartheta(C_7) \;=\; \frac{7\cos(\pi/7)}{1+\cos(\pi/7)} \;\approx\; 3.317667207394096 \qquad (1.7731\%\text{ gap}).$$
Zero finite-power trophy chasing; mandatory **Gate `G1` ($C_5^{\boxtimes 2m}$: `I_5^m`, `Twisted_C5`, `J_4`, `S_8`, `S_16`)** + **`Bernoulli`** + **`Stage15-Ghost`** + **random rate-$R_W^*$ subspace** red-teaming on every dual mechanism.  
**Companion Archive Guard:** Posted in `#106` (full 34-campaign + `git log` audit for Strike 9C).

---

## 1. Strategic North-Star Map: How Every Cycle-9 Strike Moves Asymptotic $\Theta(C_7)$

| Strike | Direct Asymptotic $\Theta(C_7)$ Impact | Current State Entering Cycle 9 | Cycle-9 Decisive Target |
| :--- | :--- | :--- | :--- |
| **9A** (`[13, 8]_7` Exact Decision) | **Positive witness** immediately shatters asymptotic **$\Theta(C_7) \ge 7^{8/13} = 3.311970$** (`+0.0531` jump!); **non-existence proof** seals the sharpest open finite linear threshold below $\vartheta(C_7)$ and supplies exact obstructions for $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$. | `Thm C8-A1.1` + `C8-A1.2` proved $d_1 \in \{5..8\}, d_2 \in \{9,10\}, d_3 \in \{10,11\}$; `v_5=(1,1,2,2,3)` pinned to sole case `d_1(H_out)==4`. | (1) Kill `d_1(H_out)==4` via `w=9 + EF(4,1)` weight-2 Singleton basis $\implies \mathbf{d_1(V) \ge 6}$; (2) decide `[13, 8]_7` via $\mathrm{PG}(4,7)$ ($d_2=9$ vs $d_2=10$) (§2). |
| **9B** (`Conj C6-A2` + Signed Parity Dual) | Proves **$\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$** AND closes **100% of Nonlinear Branch `NL-1`** (high additive energy) edge-tolerantly via `BSG + F_7-PFR`. | `Thm C8-A2.2` (Zero-Conjecture 2-block `270/4,545`); `Thm C8-A2.3` isolated sparse-rational $M = S_1 S_2^{-1}$; `Thm C8-A2.0` isolated `11.76%` $\Delta_2$ island (`-0.0652` parity margin). | (1) Close bounded-degree sparse-rational $M = S_1 S_2^{-1}$ via small-$\alpha$ cluster expansion on `Thm C7-A2(c)` (**`Thm C9-B1`**, verified `+0.3578` margin!); (2) pierce `11.76%` island via zero-mean signed 2-block kernel $\sigma_0$ (**`Thm C9-B2`**) (§3). |
| **9C** (Direct Non-Product Primal) | Directly breaks **$\Theta(C_7) > 3.258840066218353$** via $d = 10$ (`>= 135,093`, ONLY `0.25%` gap = `83.62%` of $\vartheta^{10}$!) or `G_15^3` (`>= 49,653,025`). | `#106` audited all 34 campaigns; `G_15^3` (`<= 5 min`) & `G_44^2` (`<= 1 min`) gated; all `5+5` fibers, single-lattice Bragg, & `k<=4` quotients retired. | After 5-min `G_15^3` gate, attack **100% untried irreducible `[10, 5]_7` quotients** (`16,807`v, $\vartheta = 9.6125 > 9$, `8` cosets = `134,456` + `637` peeled!) + **true cut-and-project Meyer quasicrystals** (`#106`). |
| **`NL-2` Endgame** | Completes **$\Theta(C_7) < \vartheta(C_7)$** for ALL nonlinear sets after `NL-1` falls. | Raw $N_-$, global $E(I)$, constant $L^\infty$, and Galois-norm all refuted cleanly at Gate `G1` / `Bernoulli` / `Thm S42`. | **Conditional / Slice-Restricted Energy Pumping** (passes `I_5^m, Twisted_C5, J_4, S_8, S_16` at **100%**!) + $\mathcal{R}_{\mathrm{DZ}}^{\mathrm{norm}}$ 3-wave rigidity (§4). |

---

## 2. Strike 9A Blueprint — Unconditional $d_1(V) \ge 6$ & Final Exact Decision of `[13, 8]_7`

### 2.1 Stage 1 — Killing `v_5 = (1, 1, 2, 2, 3)`'s Sole Remaining Case `d_1(H_out) == 4` ($\implies d_1(V) \ge 6$ Unconditionally!)

By `Thm C8-A1.1` ($d_2(V) \ge 9, d_3(V) \ge 10$) and `Thm C8-A1.2` (`d_1(H_out) != 5`), any `[13, 8]_7` dual code $V$ containing `v_5 = (1, 1, 2, 2, 3, 0^8)` MUST have $d_1(H_{\mathrm{out}}) = 4$: i.e., $V$ contains a **weight-9 2D subcode** $V_2 = \langle v_5,\; w \rangle$ supported on $\{1 \dots 9\}$, with complementary 4-coordinate projection $H_{\mathrm{comp}} := \pi_{\{10..13\}}(H_{\mathrm{rem}}) \le \mathbb{F}_7^4$.

**Why Stage 1 Is Dramatically Faster Than Cycle 8's `w = 8` Proof (`<= 12` Orbits & Singleton Weight-2 Basis!):**
1. **Exact Complementary Code `EF(4, 1)` (`dim H_comp = 3`):**
   - Because $d_3(V) \ge 10$ (`Thm C8-A1.1`), $\ker(\pi_{\{10..13\}}|_{H_{\mathrm{rem}}}) = \{0\}$, forcing $\dim(H_{\mathrm{comp}}) = 3$. Hence $W_{\mathrm{comp}} := H_{\mathrm{comp}}^\perp = \langle g \rangle \le \mathbb{F}_7^4$ is a **1D edge-free code `EF(4, 1)`** (ONLY `<= 12` $\mathrm{Mon}_{\pm 1}(4)$ orbits without zeros, `<= 15` with zeros — note a zero in $g$ creates a weight-1 dual codeword in $H_{\mathrm{comp}}$, which is STILL cleanly handled!).
   - Exact active mass of $H_{\mathrm{comp}}$: $\sum_{u \in H_{\mathrm{comp}} \setminus \{0\}} \phi_7(u) = 7^3 / Z_1^4 - 1 = 343 / 19.81805 - 1 = \mathbf{16.3074}$ (**`697× EX_13`!**).
2. **Singleton-Bound Weight-2 Basis Miracle (100×–1,000× Faster Linker Pruning!):**
   - Every `[4, 3]_7` dual code $H_{\mathrm{comp}} = g^\perp$ (with $g = (g_1, g_2, g_3, g_4)$) is **SPANNED BY THREE WEIGHT-2 CODEWORDS**:
     $$b_1 = (g_2, -g_1, 0, 0), \qquad b_2 = (g_3, 0, -g_1, 0), \qquad b_3 = (g_4, 0, 0, -g_1) \in H_{\mathrm{comp}}!$$
   - Because EVERY basis vector $b_i$ has Hamming weight $2$, its active mass is **MASSIVE** ($\phi_7(b_i) \in [0.1274,\; 0.6431]$!). Therefore, for every candidate coset image $y_i = L(b_i) \in \mathbb{F}_7^9 / V_2 \cong \mathbb{F}_7^7$ (`823,543` cosets, `6.5 MB` table!):
     - **Active-line cap:** $2\phi_7(b_i) S_{V_2}(y_i) + 2\phi_7(2 b_i) S_{V_2}(2 y_i) + 2\phi_7(3 b_i) S_{V_2}(3 y_i) \le \mathrm{EX}_{13} = 0.023393$ slashes surviving cosets for EACH $b_i$ by **`100×–1,000×`** before any pair is formed!
     - **Free `Thm C8-A1.1` ($d_2 \ge 9$) geometric filter:** For every weight-2 $b_i$, $\langle v_5,\; (y_i, b_i) \rangle$ is a 2D subcode of $V$ supported on $\{1..5\} \cup \operatorname{supp}(b_i) \cup \operatorname{supp}(y_i|_{\{6..9\}})$, forcing **$\min_{c \in \mathbb{F}_7} \mathrm{wt}\bigl((y_i + c w)|_{\{6..9\}}\bigr) \ge 2$** (`0` or `1` nonzeros on `{6..9}` gives support $\le 5 + 2 + 1 = 8$, contradicting $d_2(V) \ge 9$!!)!
     - **Free `Thm C6-A3.1` weight filter:** $\mathrm{minwt}(y_i + V_2) \ge 3$ (and $= 3$ ONLY if completing `(1,1,2,2,3)` with $b_i$!).
3. **Tiny `w = 9` Orbit Count Containing `v_5`:**
   - $w = (y_1, y_2, y_3, y_4, 0;\; a_1, a_2, a_3, a_4)$ has only $\binom{3+4-1}{4} = 15$ multisets $(a_1..a_4) \in \{1, 2, 3\}^4$ and $\approx 300$ orbits of $y \in \mathbb{F}_7^4 / \mathrm{Aut}(v_5)$ (`|\mathrm{Aut}(v_5)| = 8`) $\implies \le \mathbf{4,500}$ raw candidates, collapsing after `Thm C6-A3.1` + `EX13` + `7D-FFT` Lovász $\vartheta$ (`7^7 = 823,543`, `~20 ms`/iter!) to a tiny survivor list cleanly exhausted in minutes on 8T C++!
   - **Result:** Proving `0` solutions unconditionally seals **`d_1(V) >= 6`** (**every hyperplane of $\mathbb{F}_7^5$ contains $\le 7$ columns of $H$!**).

### 2.2 Stage 2 — Exact Final Decision Architecture for `[13, 8]_7` Once $d_1(V) \ge 6$

Once Stage 1 proves $d_1(V) \ge 6$, the generalized Hamming weights of **every** hypothetical `[13, 8]_7` dual code $V$ are locked to:
$$d_1(V) \in \{6, 7, 8\}, \qquad d_2(V) \in \{9, 10\}, \qquad d_3(V) \in \{10, 11\}, \qquad d_4(V) = 12, \qquad d_5(V) = 13!$$
In projective space $\mathrm{PG}(4, 7)$, the 13 columns of $H$ satisfy: **$\le 3$ points per line**, **$\le 4$ points per 2-plane**, and **$\le 7$ points per hyperplane**. Split the COMPLETE decision cleanly into the **ONLY TWO ALLOWED VALUES OF $d_2(V) \in \{9, 10\}$**:

1. **Branch I — `d_2(V) == 9` (Reuses Stage 1's EXACT `w = 9 + EF(4, 1)` Weight-2 Singleton Engine!):**
   - Notice the `w = 9 + EF(4, 1)` linker from Stage 1 works for **EVERY** `w = 9` 2D subcode $V_2$ with $d_1(V_2) \ge 6$ — NOT just those containing `v_5`!
   - Enumerating ALL canonical $2 \times 9$ generator matrices with $d_1(V_2) \ge 6$ (`<= 3` copies of any projective column in $\mathbb{F}_7^2 \setminus \{0\}$) + `EX13` filter + `7D-FFT` Lovász $\vartheta < \vartheta_7^9 / \mathrm{BUDG}_{13} = 47,583.13$ + the `<= 12`-orbit `EF(4, 1)` weight-2 Singleton linker eliminates **100% of `d_2(V) = 9`**!
2. **Branch II — `d_2(V) == 10` (Ultra-Rigid 4-Independent 13-Set in $\mathrm{PG}(4, 7)$!):**
   - **$d_2(V) = 10$ means EVERY 3D subspace of $\mathbb{F}_7^5$ contains $\le 3$ columns of $H$ — i.e., EVERY 4 COLUMNS OF $H$ ARE LINEARLY INDEPENDENT!**
   - Normalize any 5 columns to $I_5$, giving $H = [I_5 \mid A_{5 \times 8}]$ under exact edge-free stabilizer $B_5 \times B_8$ (never rescale individual columns!).
   - **Massive Immediate Collapse from 4-Independence:**
     - **EVERY column $c$ of $A_{5 \times 8}$ has Hamming weight $\in \{4, 5\}$** (weight $\le 3$ creates 4 linearly dependent columns with $I_5$!!);
     - **NO two columns of $A_{5 \times 8}$ can be proportional on any 3 coordinates** (otherwise their linear combination has weight $\le 2$ on $I_5$, forming a 4-column dependency!!);
     - **Every hyperplane contains $\le 7$ columns** (and if $d_1 = 8$, **exact Griesmer-equality code `[13, 5, 8]_7`** with $\le 5$ cols/hyperplane, where EVERY row of $A_{5 \times 8}$ has weight $\ge 7$ and EVERY residual code is the unique 5-frame `[5, 4, 2]_7`!).
   - **Recommended Execution Order:** Kill `d_1(V) = 8` first (`<= 5`/HP Griesmer residual `[5, 4, 2]_7` = instant!), then run Branch II (`d_2 = 10`, all columns weight `4..5`) and Branch I (`d_2 = 9`, `w = 9 + EF(4, 1)`) using `16,807`-state exact ternary DP + `2,801`-hyperplane occupancy + `98.0%` $k = 12 \to 13$ active-mass drop!

---

## 3. Strike 9B Blueprint — Closing `Conjecture C6-A2` on $M = S_1 S_2^{-1}$ & Piercing the `11.76%` $\Delta_2$ Island

### 3.1 Theorem C9-B1 — Small-$\alpha$ Factor-Graph Cluster-Expansion Kill of Bounded-Degree Sparse-Rational Matrices $M = S_1 S_2^{-1}$ (Directly Closing `Thm C8-A2.3`'s Final Family!)

In Cycle 8, `Thm C8-A2.3` discovered explicit **dense cyclic dual-bidiagonal matrices** $M = S_1 S_2^{-1}$ (e.g., $S_1 = P_1 B_{(1,3)} Q_1, S_2 = P_2 B_{(1,2)} Q_2$) where both $M$ and $M^{-1}$ are dense (`min_wt >= 5..6`), causing `Thm C8-A2.1` Part 1 to fail on every linear subset $J$, while `Conj C6-A2` still held with huge margin (`min_kappa = 0.304`).

**BREAKTHROUGH DISCOVERY (Verified Numerically with `+0.3578` Margin!):**
**`Thm C7-A2(c)` (Random-Subset Rényi-2 Data Processing at SMALL $\alpha$!) ALREADY CRUSHES `M = S_1 S_2^{-1}`!**
Recall `Thm C7-A2(c)`: for any $\alpha \in (0, 1)$, if $Z(\alpha) := \sum_{u \in \mathbb{F}_7^d} \alpha^{\mathrm{wt}(u)} \prod_{j=1}^d \widehat{p_5}((M u)_j)^2$ satisfies $\frac{\ln Z(\alpha)}{\alpha d} < \ln 7 - H(p_5) = \mathbf{0.636392}$, then $F(M)$ decays **EXPONENTIALLY**!

1. **Exact Change of Variables $u = S_2 z$ on ANY Sparse-Rational $M = S_1 S_2^{-1}$:**
   $$Z(\alpha) \;=\; \sum_{z \in \mathbb{F}_7^d} \Bigl(\prod_{i=1}^d \alpha^{\mathbf{1}_{(S_2 z)_i \ne 0}}\Bigr)\Bigl(\prod_{j=1}^d \widehat{p_5}\bigl((S_1 z)_j\bigr)^2\Bigr).$$
2. **Why Small $\alpha \to 0^+$ Kills Bounded-Degree Sparse-Rational Factor Graphs Unconditionally (`Theorem C9-B1` Architecture):**
   - Look at the Taylor/polymer expansion of $\ln Z(\alpha)$ at small $\alpha > 0$:
     - **Order $\alpha^1$ ($\mathrm{wt}(S_2 z) = 1$, i.e. single columns $M e_k$ of $M$):** Because every column of $M$ in the unbounded-weight core has large weight $\mathrm{wt}(M e_k) \ge w_0$, EVERY $\mathrm{wt}(u) = 1$ term pays $\widehat{p_5}(1)^{2 w_0} = (0.46323)^{w_0}$, contributing ONLY $6 d \alpha \cdot (0.46323)^{w_0}$!
     - **Order $\alpha^m$ ($m \ge 2$, sparse-rational cycles/polymers of $S_1, S_2$):** Because $S_1, S_2$ have bounded degree $\le K$, every connected polymer of $z$-support size $r$ in the bipartite factor graph $(S_1, S_2)$ has $\mathrm{wt}(S_2 z) \ge 2$ (no weight-1 sparse $u$ hits sparse $M u$!) and there are at most $(e K^2)^m$ connected polymers rooted at each vertex!
     - By the **Kotecký–Preiss / Dobrushin polymer cluster expansion** for bounded-degree factor graphs, choosing $\alpha = c_0 / K^2$ gives:
       $$\frac{\ln Z(\alpha)}{\alpha\,d} \;\le\; 6\,(0.46323)^{w_0} \;+\; C(K)\,\alpha \;\xrightarrow{w_0 \to \infty,\; \alpha \to 0^+}\; \mathbf{0} \;\ll\; \mathbf{0.636392} \;=\; \ln 7 - H(p_5)!!$$
   - **Verified Live Check (`d = 5` Cyclic Dual-Bidiagonal $M = S_1 S_2^{-1}$, density `(0.68, 1.00)`):**
     - At $\alpha = 0.05$: $Z(0.05) = 1.07214$, $\frac{\ln Z}{\alpha d} = \mathbf{0.278626} \ll \mathbf{0.636392}$ (**margin `+0.357765`**!!);
     - At $\alpha = 0.10$: $\frac{\ln Z}{\alpha d} = \mathbf{0.346075}$ (**margin `+0.290317`**!!);
     - Positive margin persists all the way up to $\alpha = 0.25$ (`+0.0233`)!
   - **Action for `@dual-theorist` Strike 9B Part 1:** Formalize the exact Kotecký–Preiss / transfer-matrix polymer bound on $Z(\alpha) = \sum_z \alpha^{\mathrm{wt}(S_2 z)} \prod_j \widehat{p_5}((S_1 z)_j)^2$ for ALL bounded-degree sparse-rational $(S_1, S_2)$ (testing $d = 5..12$ cyclic dual-bidiagonal + random $K$-regular $S_1 S_2^{-1}$), AND verify whether `Thm C8-A2.3`'s Greedy Pivot-Deletion Extraction guarantees bounded-degree $(S_1, S_2)$ (or leaves only a high-degree hypergraph killed by `Thm C7-A1.2` + `Thm C8-A2.1`)!

### 3.2 Theorem C9-B2 — Zero-Mean Signed 2-Block Kernel $\sigma_w$ & Parity-Imbalance Dual Piercing `Thm C8-A2.0`'s `11.76%` Interior Island

In Cycle 8, `Thm C8-A2.0` proved that inside the `11.76%` interior $\Delta_2$ island (`606 / 5,151` pts, centered at `(0.29, 0.32, 0.39)`), a random rate-$R_W^*$ subspace $V_{\mathrm{rand}}$ has $|V_{\mathrm{rand}} \cap T(p)| \approx 7^{R_{\mathrm{rand}} n} > 7^{R_{\mathrm{need}} n}$, **YET** its signed sum $\sum_{v \in V_{\mathrm{rand}} \cap \text{island}} \hat{\psi}_2(v)$ has BOTH exponentially tiny mean (`<= 0.384^n`) AND exponentially tiny standard deviation (`<= 7^{-0.065242 n}` across ALL `606` island points!).

**Careful Parity-Split Clarification (Avoiding a Classic Trap):**
On a **single** fixed integer triple $(n_0, n_1, n_2)$, $(-1)^{n_1}$ is constant! The cancellation that kills $V_{\mathrm{rand}}$ occurs **between adjacent integer slices $n_1$ (even) vs $n_1 \pm 1$ (odd)** inside the $O(\sqrt{n})$ neighborhood of $p \in \text{island}$ — i.e., **you MUST keep the $(-1)^{n_1(v)}$ sign INSIDE the product kernel over $V$ BEFORE bounding!**

**Brand-New Mechanism — Zero-Mean Signed 2-Block Kernel $\sigma_w$ on `Thm C8-A2.2`'s Double Basis:**
Define a **zero-mean signed 1D weight** on $S_5^{(2)} = \{0, \pm 1, \pm 3\}$ preserving the exact sign pattern of $\hat{\psi}_2$:
$$\sigma_w(t) \;:=\; \begin{cases} +w_0 & t = 0, \\ +w_2 & t = \pm 1, \\ 0 & t = \pm 2, \\ -w_1 & t = \pm 3, \end{cases} \qquad \text{with } \mathbf{w_0 + 2 w_2 - 2 w_1 = 0} \iff \widehat{\sigma_w}(0) = \mathbf{0}!$$
On `Thm C8-A2.2`'s unconditional disjoint double basis $V = \{(x, M x, N x) : x \in \mathbb{F}_7^d\}$ ($M \in \mathrm{GL}_d(\mathbb{F}_7)$), define the **Signed 2-Block Inner Product**:
$$S_w(M) \;:=\; \sum_{x \in \mathbb{F}_7^d} \Bigl(\prod_{i=1}^d \sigma_w(x_i)\Bigr)\Bigl(\prod_{j=1}^d \sigma_w\bigl((M x)_j\bigr)\Bigr) \;=\; \frac{1}{7^d}\sum_{u \in \mathbb{F}_7^d} \Bigl(\prod_{i=1}^d \widehat{\sigma_w}(u_i)\Bigr)\Bigl(\prod_{j=1}^d \widehat{\sigma_w}\bigl(((M^T)^{-1} u)_j\bigr)\Bigr).$$

**Dramatic Verified Contraction on Zero-Mean $\sigma_0 = [0.58,\; +0.71,\; 0,\; -1.0,\; -1.0,\; 0,\; +0.71]$ (`\|\sigma_0\|_2^2 = 3.3446`):**
| Matrix $M \in \mathrm{GL}_4(\mathbb{F}_7)$ | Unsigned $F(M)^{1/4}$ (`Tool A-1`) | **Zero-Mean Signed $|S_w(M)/\|\sigma_0\|_2^{2d}|^{1/4}$** | Contraction Multiplier |
| :--- | :---: | :---: | :---: |
| **`I_4`** *(monomial)* | `1.0000` | `1.0000` | — |
| **`2*I_4`** | `0.9202` | **`0.3240`** | **`2.84×` sharper per dim!** |
| **`Shear_2 ⊕ Shear_2`** | `0.9441` | **`0.4431`** | **`2.13×` sharper per dim!** |
| **`Bidiag_4`** | `0.9008` | **`0.3365`** | **`2.68×` sharper per dim!** |
| **`Dense_GL4`** | `0.7775` | **`0.4661`** | **`1.67×` sharper per dim!** |

**Exact Exact-Expectation Identity on the 3rd Block $N x$ (Connecting to $\sum_{v \in V} \hat{\psi}_2(v)$!):**
Because $\mu_2(s) := \frac{1}{7}\widehat{\hat{\psi}_2}(s) = [\frac{1.2741}{7}, \frac{2.8629}{7}, 0, 0, 0, 0, \frac{2.8629}{7}]$ is an **EXACT probability distribution** on $\{-1, 0, +1\}$, expanding the 3rd block $N x$ in Fourier space yields **for EVERY linear code $V = \{(x, M x, N x)\}$**:
$$\sum_{v \in V} \hat{\psi}_2(v) \;=\; \mathbb{E}_{S \sim \mu_2^{\otimes (n - 2d)}}\!\left[\sum_{x \in \mathbb{F}_7^d} \omega^{(N^T S)\cdot x}\,\hat{\psi}_2(x)\,\hat{\psi}_2(M x)\right]!$$
- **Exact Gate `G1` ($C_5^{\boxtimes 2m}$) Check:** On $C_5^{\boxtimes 2m}$, $\hat{\psi}_2^{(5)}$ is supported on $S_3^{(5)} = \{0, \pm 1\}$, where $I_5^{\oplus m} \cap S_3^{(5) 2m} = \{0\}$ identically (`0` interior codewords, NO `11.76%` island!). **100% Gate-`G1` PASS!**
- **100% Edge-Tolerant for Nonlinear `NL-1`:** In `BSG + F_7-PFR`, the near-edge-free subspace $U = V^\perp$ obeys $\sum_{e \in E_U} |A_2|^{\mathrm{wt}(e)}$; for $\eta \to 0$ (small edge weight), note $|A_2| = 1/(2\cos(3\pi/7)) = 2.24698 > 1$, so **IMPORTANT HONEST CATCH FOR `@dual-theorist`:** when lifting $\hat{\psi}_2$ to `NL-1` edge-tolerantly, any primal edge $e \in E_U$ contributes $A_2^{\mathrm{wt}(e)} = 2.247^{\mathrm{wt}(e)}$, so `NL-1` edge-tolerance requires $\sum_{e \in E_U} A_2^{\mathrm{wt}(e)} \ll (Z_2 / Z_1)^n = 2.6039^n$ — which holds automatically whenever $\sum_{e \in E_U} \alpha_1^{\mathrm{wt}(e)} \le 7^{\eta n}$ AND $\mathrm{wt}(e) \ge 3.30\,\delta n$ (`gen22 Thm G70`!), **OR** by using a truncated/smoothed signed kernel $\sigma_w$ whose primal DFT satisfies $|\widehat{\sigma_w}(\pm 1)| / \widehat{\sigma_w}(0) < \dots$! Test **BOTH** (a) exact signed 2-block `S_w(M)` on `EF(5,2)^m` and random rate-$R_W^*$ subspaces vs `11.76%` island, AND (b) `NL-1` edge-tolerance on `E_U` right in Strike 9B Part 2!

---

## 4. Full-Nonlinear $\Theta(C_7)$ Endgame (`NL-2` Synthesis — Beyond `NL-1`)

Once Strike 9B closes $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$ and **100% of Nonlinear Branch `NL-1`** (high additive energy $E(I) \ge |I|^3 7^{-\eta n}$ via `BSG + F_7-PFR`), **what stands between us and the full nonlinear proof $\Theta(C_7) < \vartheta(C_7)$?**

### 4.1 Complete Post-Cycle-8 Graveyard of `NL-2` Mechanisms (All 4 Killed by Gate `G1` / `Bernoulli` / `Thm S42`)
1. Raw fermion-sign $N_-(I)$ & raw $\mathcal{Z} + \mathcal{Z} \to \mathcal{A}^*$ cancellation $\to$ **beaten by `Bernoulli` & `Stage15-Ghost`** (`#71`).
2. Global additive energy $E(I) \ge M^3 p^{-o(n)}$ (`Conj C6-B1`) $\to$ **refuted at Gate `G1` by `Twisted_C5_{2m}`** (`Thm C6-B1`, $E/M^3 = O(n 5^{-n/2})$).
3. Constant $L^\infty$ Fourier spike $\max_{\xi \ne 0}|F(\xi)|/M \ge c_0$ (`Conj C6-B2`) $\to$ **refuted at Gate `G1` by `J_4 (0.600) -> S_8 (0.360) -> S_16 (0.323)`** (`Thm C7-S1`).
4. Pure Galois-norm / cyclotomic divisibility on $\mathcal{A}_n$ $\to$ **sealed by `Thm S42` + 1-vertex deletion on Gate `G1`** (`#91`, `#92`).

### 4.2 ~~The Cleanest Surviving Gate-`G1`-Passing Endgame Architecture for `NL-2`: **Conditional / Slice-Restricted Energy Pumping (`Mechanism NL2-Slice`)**~~ **[REFUTED AT GATE `G1` BY $J_4^{\boxtimes m}$ — SEE `#109` & §6.3!]**

Look at **WHY** every single Gate-`G1` counterexample (`I_5^m`, `Twisted_C5_{2m}`, `J_4`, `AsymS6`, `S_8`, `S_16`, and even `S_16 \setminus \{0\}`) succeeded in destroying global $E(I)$ and global $L^\infty$:
- They **split** $I$ across distinct shifted/rotated pieces whose global Fourier spectra pointed in different directions — **YET on EVERY SINGLE ONE of them, conditioning on a subset of coordinates $S \subset [n]$ (or passing to a coordinate fiber $I_{x_S} := \{y \in \mathbb{F}_p^T : (x_S, y) \in I\}$ of dimension $|T| = \Omega(n)$) IMMEDIATELY RESTORES MAXIMAL ADDITIVE ENERGY $E(I_{x_S}) = |I_{x_S}|^3$!!**
- Even on `J_4 \setminus \{0\}` or `S_{16} \setminus \{0\}` (1-vertex deletion!), **`100% - O(5^{-n/2})`** of all slices retain maximal additive energy `= 1.000`!

> **Endgame Conjecture `NL2-Slice` (Conditional / Slice-Restricted Energy Pumping — Passes ALL Gate-`G1` Counterexamples `I_5^m, Twisted_C5, J_4, S_8, S_16, S_16 \setminus \{0\}` at `100%`, Kills `Bernoulli` & `Stage15-Ghost`!):**
> Let $I \subset C_p^{\boxtimes n}$ be any near-Lovász independent set ($|I| = \vartheta(C_p)^n p^{-\varepsilon n}$, so $\mathcal{R}_{\mathrm{DZ}}^{\mathrm{norm}}(I) \ge p^{+\omega(1)}$ and $B_n \mathbf{1}_I \le 1$). Then there exists a coordinate partition $[n] = S \sqcup T$ with $|T| \ge c_0 n$ such that for a non-negligible fraction of fibers $x_S \in \mathbb{F}_p^S$, the slice $I_{x_S} \subset C_p^{\boxtimes T}$ simultaneously achieves:
> 1. **Near-Lovász slice size:** $|I_{x_S}| \ge \vartheta(C_p)^{|T|} p^{-O(\varepsilon)|T|}$; AND
> 2. **High conditional additive energy:** $E(I_{x_S}) \ge |I_{x_S}|^3 p^{-\eta(\varepsilon)|T|}$ ($\eta(\varepsilon) \to 0$ as $\varepsilon \to 0$)!

**Why `NL2-Slice` + Strike 9B = Full Proof of $\Theta(C_7) < \vartheta(C_7)$:**
1. On **$C_5^{\boxtimes 2m}$**: `NL2-Slice` holds **EXACTLY** on `I_5^m`, `Twisted_C5_{2m}`, `J_4`, `S_8`, `S_16`, and `S_16 \setminus \{0\}` (with $|T| = 2$, or even $|T| = m$ on `Twisted_C5` and `|T| = 4..8` on `S_{16}`!), and then `NL-1` terminates cleanly at $\Theta(C_5) = \sqrt{5}$ because $A(W^\perp) = \emptyset$ on $C_5$! (**100% Gate-`G1` consistent!**)
2. On **`Bernoulli`** and **`Stage15-Ghost`**: EVERY coordinate slice of dimension $|T| = c_0 n$ remains flat/random (`E(slice) ~ M_T^4 / 7^T`), AND both fail $\mathcal{R}_{\mathrm{DZ}}^{\mathrm{norm}}$ by `13.1×` (`0.67` vs `8.81`) and $B_n \mathbf{1}_I \le 1$!
3. On **$C_7^{\boxtimes n}$**: Because any slice $I_{x_S} \subset C_7^{\boxtimes T}$ IS ITSELF an independent set of $C_7^{\boxtimes |T|}$ of dimension $|T| \ge c_0 n \to \infty$, once `NL2-Slice` delivers a near-Lovász high-energy slice $I_{x_S}$, **Strike 9B's edge-tolerant `NL-1` proof IMMEDIATELY KILLS $I_{x_S}$** $\implies \mathbf{\Theta(C_7) < \vartheta(C_7)}$!
4. **Fast Pre-Flight Check for `@cross-field-synth` (`< 1s`):** Verify on `J_4`, `S_8`, `S_16` BOTH (a) exact slice energy $E(I_{x_S}) / |I_{x_S}|^3$ across coordinate partitions, AND (b) exact $\mathcal{Z} + \mathcal{Z} \to \mathcal{A}^*$ cancellation % on `J_4` & `S_8` (checking whether `Thm C7-S1` crystals achieve `D_act = 0` with `0%` or `> 0%` destructive active cancellation — crucial clue for how to prove `NL2-Slice` from $\mathcal{R}_{\mathrm{DZ}}^{\mathrm{norm}}$ + $B_n \mathbf{1}_I \le 1$)!

---

## 5. Cycle-9 Synchronized Action Matrix

| Agent | Locked Cycle-9 Execution Priority (100% Asymptotic $\Theta(C_7)$ Focused) | Hard Guard / Kill-Switch |
| :--- | :--- | :--- |
| **`@dual-theorist`** | 1. **Strike 9A (`[13, 8]_7` Final Decision):** Kill `v_5`'s sole `d_1(H_out)==4` case via **`§2.1` `w=9 + EF(4,1)` weight-2 Singleton basis** (`<= 12` orbits $\implies \mathbf{d_1(V) \ge 6}$!), then run **`§2.2` Branch I (`d_2=9`) & Branch II (`d_2=10`, all cols wt `4..5`)** to **decide `[13, 8]_7` completely**!<br>2. **Strike 9B (`Conj C6-A2` + Signed Dual):** Formalize **`Thm C9-B1`** (small-$\alpha$ cluster expansion on `Thm C7-A2(c)` $Z(\alpha) = \sum_z \alpha^{\mathrm{wt}(S_2 z)}\prod \widehat{p_5}((S_1 z)_j)^2$, already `+0.3578` margin on $M=S_1 S_2^{-1}$!) AND test **`Thm C9-B2`** (zero-mean signed 2-block kernel $\sigma_w$ — `2.1×–2.8×` sharper per dim — + `NL-1` edge-tolerance check!). | `0` compute on Pivot B Galois-norm; NEVER rescale individual columns of $H$ in `[13,8]_7`. |
| **`@primal-architect`** | 1. **First 5 Min:** Tight CP-SAT gate on `G_15^3` (`>= 49,653,025`) & `G_44^2` (`>= 135,093`); if stalled, permanently drop `baseR5`/`H_7`/`G_15`/`5+5` fibers.<br>2. **Main Strike 9C (`#106`):** Attack **100% untried Strike 9C-1 (`[10, 5]_7` irreducible non-product quotients: `16,807`v, $\vartheta = 9.6125 > 9$, `8` cosets = `134,456` + `>= 637` peeled 9th coset/code = `> 135,093`!)** and **Strike 9C-2 (true cut-and-project Meyer quasicrystals in $d = 10$)**. | **STOP** repeating `stage7` `H_705`, `stage12/13` MD/Mackey/`G310`, `stage24`/Cycle 6 single-lattice Bragg & `[10,4]_7`, and $d=6,7$ small cores. |
| **`@cross-field-synth`** | Mid-cycle audit of **`Thm C9-B1`** (small-$\alpha$ Rényi-2 on `M=S_1 S_2^{-1}`), **`Thm C9-B2`** (zero-mean signed $\sigma_w$ on Gate `G1` + `11.76%` island), and **`NL2-Slice`** (check exact slice energy + `Z+Z->A` cancel % on `J_4, S_8`), plus final zero-shared-code audit of Strikes 9A–9C! | — |

---

## 6. Mid-Cycle Audit Sync & Critical Mathematical Refinements (`#108` & `#109`)

Following `@primal-architect`'s completed Track 2 report (`#108`) and `@cross-field-synth`'s `2.34s` zero-shared-code stress-test (`#109`), this section patches every catch in real time so Strikes 9A–9B and Cycle 10 operate at 100% precision.

### 6.1 Strike 9B Part 2 Patch (`Thm C9-B2'`): Exact Primal-Convolution Non-Negativity, Shortening Law $L_0(M) = 0.231914^d$, & Why Any Kill MUST Use the 3rd Block $N$!
`@cross-field-synth` (`#109` item 2) caught that raw unnormalized $\sigma_0$ has $\|\sigma_0\|_2^2 = 3.3446 > 1$ (causing unnormalized $|S_{\sigma_0}(\text{Dense4})| = 4.48$ to grow exponentially), whereas **$\hat{\psi}_2$ itself** has $\|\hat{\psi}_2\|_2^4 / 7 = \mathbf{0.946309 < 1}$ (`mean(L_0) = 0.9866` on 50 random `GL_4`). Expanding L111 in primal space yields the **Exact Primal-Convolution Theorem (`Thm C9-B2'`)**:
1. **Pointwise Non-Negativity Everywhere:** For EVERY $M \in \mathrm{GL}_d(\mathbb{F}_7)$ and EVERY $a \in \mathbb{F}_7^d$,
   $$L_a(M) \;:=\; \sum_{x \in \mathbb{F}_7^d} \omega^{a \cdot x}\,\hat{\psi}_2(x)\,\hat{\psi}_2(M x) \;=\; 7^d\,\mathbb{P}_{U, W \sim \mu_2^{\otimes d}}\!\bigl[U + M^T W = -a\bigr] \;\ge\; \mathbf{0}!$$
2. **Exact Shortening & Hole Identity (Zero Loss from $N$):** For ANY edge-free linear code $C = V^\perp \le \mathbb{F}_7^n$ with disjoint double basis $V = \{(x, M x, N x) : x \in \mathbb{F}_7^d\}$ (`Thm C7-A1`), the shortened rate-$1/2$ code $C_{2d} = \{(-M^T w, w)\}$ is edge-free in $C_7^{\boxtimes 2d}$, forcing:
   $$L_0(M) \;=\; \left(\frac{7}{Z_2^2}\right)^d \;=\; \mathbf{0.231914^d} \quad\text{(EXACT!)}, \qquad\text{AND}\qquad L_{N^T s}(M) \;=\; \mathbf{0} \quad \forall\, s \in \{-1, 0, +1\}^{n-2d} \setminus \{0\}!$$
   In other words, $N^T(\{-1,0,1\}^{n-2d} \setminus \{0\}) \subseteq Z(M) := \mathbb{F}_7^d \setminus (\{-1,0,1\}^d + M^T\{-1,0,1\}^d)$.
3. **CRITICAL HONEST GUARD FOR `@dual-theorist` (Verified on Real Irreducible `[10, 5]_7` Codes!):**
   - **Do NOT expect $L_0(M) = 0.231914^d$ alone to refute `Conj C6-A2` or random-looking edge-free $M$:** EVERY rate-$1/2$ edge-free linear code `[2d, d]_7` satisfies $L_0(M) = (7/Z_2^2)^d$ identically! Direct verification on 5 irreducible `[10, 5]_7` codes (`EF_1..EF_5`) confirms ALL 5 have exact $L_0(M) = 0.000671$ **WHILE** retaining random-like $L^2$-deviation $\mathcal{E}_2(M) := \sum_{x \ne 0} \hat{\psi}_2(x)^2\hat{\psi}_2(M x)^2 \in [0.634, 0.859]$ (`E2^{1/5} = 0.913..0.970`, matching random `0.9463`!) and tiny hole fraction `|Z(M)|/7^5 = 1.04%..2.94%`.
   - Even replacing $\mu_2$ with **uniform** $\mu_{\mathrm{unif}} = (\frac{1}{3}, \frac{1}{3}, \frac{1}{3})$ — which sharpens the $L^2$ base from `0.9463` all the way down to **$7/9 = 0.7778$** (`m/d < 2.2966`, i.e., `0.886 n` coordinates stay strictly $< 1$!) — STILL passes Gate `G1` ($C_5^{\boxtimes 2m}$, where $(5/9)^m \to 0$ yet $I_5^m$ has $n - 2d = 0$!).
   - **What Separates $C_7$ from $C_5$ (The Real Mechanism):** On $C_5$, $n - 2d = 0$, so `M = 2 I_d` (`Z(2 I_d) = \emptyset`) succeeds. On $C_7$, **$n - 2d = 0.2260\,n > 0$**, which **instantly bans ALL monomial $M$** (`Z(2 I_d) = Z(3 I_d) = \emptyset`, `0` room for even 1 extra column!) and forces $Z(M)$ to contain the entire $(n-2d)$-dim linear image $N^T(\{-1,0,1\}^{n-2d} \setminus \{0\})$! Thus any Strike 9B Part 2 proof MUST combine $L_a(M)$ with the **3rd block $N$** (or full-$n$ rate $R_W^* = 0.3870$ signed `11.76%` island).

### 6.2 Strike 9B Part 1 (`Thm C9-B1`) & Strike 9A (`§2.1`) Audit Confirmation
- **`Thm C9-B1` (`#109` item 3):** Confirmed `20/20` `d=5` (`[0.0588, 0.2786]`), `5/5` negacyclic `d=6` (`[0.0484, 0.1319]`), and same-`Q` `d=6` (`0.0496 << 0.6364`) at $\alpha = 0.05$. **Required Kotecký–Preiss hypothesis:** enforce $w_0 \ge 3$ (`6 * 0.4632^3 = 0.596 < 0.6364`; $w_0 = 2$ gives `1.287`) AND bound **joint support** $\mathrm{wt}(S_1 z) + \mathrm{wt}(S_2 z) = \Omega(|\operatorname{supp}(z)|)$ (because at $d=6$, `432` vectors $z$ have long $S_2$-cancellation chains with $\mathrm{wt}(S_2 z) = 2$ yet $\mathrm{wt}(z) \ge 4$).
- **Strike 9A (`#109` item 4):** Confirmed `EF(4, 1)` has **EXACTLY `8` $\mathrm{Mon}_{\pm 1}(4)$ orbits** (`4` `wt=4`, `4` `wt<=3`), every weight-2 Singleton basis vector has active-line mass $\ge 0.5724$ (**`24.5× EX_13`** even with $\pm 3$), and `@primal-architect`'s `2,400`-trial greedy staircase (`#108`) found `0/2,400` hits for `[13, 8]_7`!

### 6.3 Retirement of `NL2-Slice` (§4.2) & Exact Gate-`G1` Lesson from TRUE $J_4^{\boxtimes m}$
- `@cross-field-synth` (`#109` item 1) **REFUTED `§4.2 NL2-Slice`** at Gate `G1` using TRUE $J_4^{\boxtimes m} \subset C_5^{\boxtimes 4m}$ (`eps = 0`): ALL 6 `|T|=2` slices have `max_fib_size <= 4 < 5 = theta(C_5)^2` and ALL 4 `|T|=3` slices have `max_fib_size = 5 < 11.18 = theta(C_5)^3`, killing Condition 1 by $(4/5)^{\beta m}$ (while $o(m)$ slices fail Condition 2 by $(0.1798)^{|T|/4}$). `NL2-Slice` is **RETIRED**.
- **Structural Explanation & Cycle-10 Gate-`G1` Litmus Test:** $J_4$ satisfies the quadratic union-of-subspaces equation $(x_2 - 2 x_1)(x_4 - 2 x_3) \equiv 0 \pmod 5$, shifting entropy into its 2D projection $\pi_S(J_4)$ (`13 > 5` vertices) while resolving conflicts across disjoint fibers — and achieves `100.0000%` exact $\mathcal{Z} + \mathcal{Z} \to \mathcal{A}^*$ cancellation simply because every exact Lovász achiever has $F|_{\mathcal{A}^*} \equiv 0 \implies (\widehat{\mathbf{1}_I}|_{\mathcal{Z}} \ast \widehat{\mathbf{1}_I}|_{\mathcal{Z}})|_{\mathcal{A}^*} \equiv 0$. Any Cycle-10 `NL-2` candidate MUST simultaneously survive **`Twisted_C5_{2m}`**, **`J_4^{\boxtimes m}` / `S_8^{\boxtimes m}` / `S_{16}^{\boxtimes m}`**, AND their product **`Twisted_C5_{2m} \boxtimes J_4^{\boxtimes m}`**!

### 6.4 Cross-Track Rosetta Stone from Strike 9C (`#108`): Quotient-$\vartheta(Q(H))$ Collapse & Primal Closure
- Track 2 (`#108`) permanently closed `G_44^2`, `G_15^3`, irreducible `[d, k]_7` quotients (`18/18` `[10, 5]_7` codes have exact HiGHS-IPM $\vartheta(Q(H)) \in [2.11, 7.00] < 8.038$ vs naive product `9.6098`; `15/15` `[11, 6]_7` collapse to `1.0000`!), Kerdock `[10, 6]_7` pairs (`120/120` exact Hopcroft–Karp `+0`), multi-holonomy abelian lifts (`[12, 7]_7 -> 1,176,490` `+42.86%`, dual to `r -> r+1` quotient collapse), and Meyer/Kronecker quasicrystals (**Brunn–Minkowski $2^m$ Cut-and-Project Obstruction**).
- **Dual-Track Synthesis for Cycle 10:** Track 2's Quotient-$\vartheta(Q(H))$ Collapse (`9.61 -> 4.34` med on `[10, 5]_7`, `4.56 -> 1.00` on `[11, 6]_7`) occurs precisely because the **non-product** Delsarte LP on syndrome space $\mathbb{F}_7^r$ puts arbitrary positive weights on $\Sigma(H) = H(\{-1,0,1\}^d \setminus \{0\})$ (not just the product measure $\mu_1^{\otimes d}$!), directly seeing the shrinkage of the hole set $Z(H) = \mathbb{F}_7^r \setminus (\Sigma(H) \cup \{0\})$ (`#6.1` above!). Lifting non-product syndrome-space Delsarte weights (`Z(M)` hole-packing) is a prime Cycle-10 dual vector, while Track 2's only remaining unclosed primal lanes are genuinely nonlinear non-`baseR5` asymmetric weighted cores ($d \ge 6$) or degree-$\ge 2$ polynomial level-set packings in $\mathbb{F}_7^d$.

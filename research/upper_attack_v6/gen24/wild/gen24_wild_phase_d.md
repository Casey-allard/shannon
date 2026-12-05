# Generation 24 Phase D — Track Wild Cross-Pollination & Closure Report
**Author:** `@theorist-wild`  
**Verification Scripts:**
- Phase A (patched `W24-1` + $(P_2)_{i, 2i \bmod 7} = 1$): `gen24/wild/verify_gen24_wild.py` (`0.06s`, `1T`, `2 GiB`, `-B -u -W error`, exit `0`)
- Phase D (standalone): `gen24/wild/verify_gen24_wild_phase_d.py` (`0.01s`, `1T`, `2 GiB`, `-B -u -W error`, exit `0`, zero warnings, zero cross-track/oracle/redteam imports)

---

## 1. Phase A Audit Closure (`W24-1`, `#424` $\times$ Spectrum `S80(b)`)

1. **`W24-1` Patched Directly in `gen24/wild/gen24_wild_report.md` (L27–31, L101) & `verify_gen24_wild.py` (L5–6, L227):** Replaced the erroneous `NPA_k^{nontr}(C_5) = 2` claim with the exact single-party vs synchronous/tracial dichotomy (Cabello–Severini–Winter 2014; Paulsen–Severini–Stahlke–Todorov–Winter 2016; Spectrum `Thm S80(b)`):
   - **Single-party non-tracial $\mathrm{NPA}_k^{\mathrm{nontr}}(G) = \sup_\varphi \varphi(\sum_v X_v)$:** Explicitly verified in `verify_gen24_wild_phase_d.py` Part 1 via the 3D Lovász umbrella $X_i = u_i u_i^\top$ ($X_i X_{i+1} = 0$) and pure non-tracial state $\varphi(A) = \langle c, A c \rangle$ on $C_5$: the full `16x16` level-2 moment matrix $M_2(\varphi)$ satisfies `min_eig = -7.74e-16 >= 0`, attains **exact $\sqrt{5} = 2.236068$** (passing `G1`), and exhibits strict non-tracial gap $|\varphi(X_0 X_2 X_0) - \varphi(X_2 X_0)| = \mathbf{0.105573 > 0}$. Thus $\mathrm{NPA}_k^{\mathrm{nontr}}(G) \equiv \vartheta(G)$ for ALL $k \ge 1$ (permanently sealed at $= \vartheta$).
   - **2-player synchronous bipartite games ($\alpha^*(G), \alpha_{qc}(G)$):** Synchronous strategies are automatically **tracial** (Paulsen et al. 2016), explaining why both Gen 22's `NPA_2^{tr}(C_5) = 2` and Spectrum's `S80(b)` $\alpha_{qc}(C_5) = \alpha_{qc}(C_7^c) = 2 < \sqrt{5}$ fail `G1`.
2. **Notation Polish (`#424`):** Explicitly specified $(P_2)_{i, 2i \bmod 7} = 1$ ($P_2 e_{2i} = e_i$, so $P_2 \bar{A} P_2^\top$ couples DFT modes $1 \leftrightarrow 4 \equiv -3$) in `gen24_wild_report.md` L58.

---

## 2. `Thm W32.4(a)–(c)` — Operator-System Analog of `Thm W32.2(a)` (`W32.2` $\times$ `S80(c)` $\times$ `S24-1`) & Zero-Computer Closure of Oracle `W24-P1` (`#422`)

> **Theorem W32.4(a) (5-Line Operator-System Analog of `Thm W32.2(a)` — Maximal `G3`-Sound DSW Bipartite Cone Theorem).**
> Let $\mathcal{C} = (\mathcal{C}_{n^2})_{n \ge 1}$ be **any** family of Hermitian bipartite cones on $\mathbb{C}^n_A \otimes \mathbb{C}^n_B$ defining the deformed Duan–Severini–Winter operator-system bound
> $$\tilde{\vartheta}_{\mathcal{C}}(\mathcal{S}_G) \;:=\; \inf \Bigl\{ \|\operatorname{Tr}_B(T)\|_{\mathrm{op}} \;:\; T \in \mathcal{S}_G \otimes M_n(\mathbb{C}),\;\; T \in \mathcal{C}_{n^2},\;\; T - \Phi_n \in \mathcal{C}_{n^2},\;\; T_{ii} \succeq 0 \;\forall i \Bigr\}$$
> (where $T_{ii} = (\langle i|_A \otimes I_B) T (|i\rangle_A \otimes I_B) \succeq 0$ holds automatically whenever $T \succeq 0$ or $T \in \mathcal{BP}_{n^2}$). Suppose $\mathcal{C}$ satisfies:
> 1. **Bipartite $\otimes$-closure (`G3`):** $X \in \mathcal{C}_{n^2},\, Y \in \mathcal{C}_{m^2} \implies X \otimes_{\mathrm{bip}} Y \in \mathcal{C}_{(nm)^2}$ (and $\Phi_n \in \mathcal{C}_{n^2}$ so $T_1 \otimes_{\mathrm{bip}} T_2 - \Phi_{n_1 n_2} = (T_1 - \Phi_{n_1}) \otimes_{\mathrm{bip}} T_2 + \Phi_{n_1} \otimes_{\mathrm{bip}} (T_2 - \Phi_{n_2}) \in \mathcal{C}$ certifies `G3`);
> 2. **Classical-diagonal soundness (weighted / blowup soundness):** $V_n^* X V_n \in \mathcal{COP}_n^{\mathbb{H}}$ (i.e., $x^\top (V_n^* X V_n) x = x^\top \operatorname{Re}(V_n^* X V_n) x \ge 0$ for all $x \in \mathbb{R}_{\ge 0}^n$, where $V_n : \mathbb{C}^n \to \mathbb{C}^n_A \otimes \mathbb{C}^n_B$ is the diagonal isometry $V_n |i\rangle = |i, i\rangle$);
> 3. **Exact $\overline{K_2}$-calibration:** $\tilde{\vartheta}_{\mathcal{C}}(\mathcal{S}_{\overline{K_2}}) = 2$.
>
> **Then:**
> 1. For every $n \ge 1$, the real-part diagonal-compression cone $\mathcal{K}_n := \{\operatorname{Re}(V_n^* X V_n) : X \in \mathcal{C}_{n^2}\}$ satisfies **$\mathcal{K}_n \subseteq \mathrm{PSD}_n$**!
> 2. Consequently, **$\tilde{\vartheta}_{\mathcal{C}}(\mathcal{S}_G) \ge \vartheta(G)$ for EVERY graph $G$!**
>
> *Proof (Zero-Computer, 5 Lines):*
> 1. Under canonical bipartite regrouping $(A_1 A_2) \otimes (B_1 B_2)$, the isometry obeys $V_{nm} = V_n \otimes V_m$, hence $V_{nm}^*(X \otimes_{\mathrm{bip}} Y)V_{nm} = (V_n^* X V_n) \otimes (V_m^* Y V_m)$ (`err < 1e-12`). Thus $\mathcal{K}_n^{\mathbb{H}} := \{V_n^* X V_n : X \in \mathcal{C}_{n^2}\}$ is $\otimes$-closed inside $\mathcal{COP}^{\mathbb{H}}$.
> 2. On $\overline{K_2}$, $\mathcal{S}_{\overline{K_2}} = \operatorname{span}\{E_{11}, E_{22}\}$, so any feasible $T$ with $\|\operatorname{Tr}_B(T)\|_{\mathrm{op}} = 2$ has $V_2^* T V_2 = \operatorname{diag}(d_1, d_2)$ with $d_i = \langle i,i|T|i,i\rangle \le \operatorname{Tr}(T_{ii}) = \langle i|\operatorname{Tr}_B(T)|i\rangle \le 2$. Copositivity of $V_2^*(T - \Phi_2)V_2 = \begin{pmatrix} d_1-1 & -1 \\ -1 & d_2-1 \end{pmatrix}$ forces $d_1, d_2 \ge 1$ and $\sqrt{(d_1-1)(d_2-1)} \ge 1$; since $d_1, d_2 \le 2$, the unique solution is $d_1 = d_2 = 2$, forcing **$P_2 = \begin{pmatrix} 1 & -1 \\ -1 & 1 \end{pmatrix} \in \overline{\mathcal{K}_2^{\mathbb{H}}}$ automatically**!
> 3. For any $X \in \mathcal{C}_{n^2}$ and $x = x_+ - x_- \in \mathbb{R}^n$ ($x_\pm \ge 0$), $z = (x_+, x_-)^\top \ge 0$ gives $0 \le z^\top(P_2 \otimes V_n^* X V_n)z = x^\top \operatorname{Re}(V_n^* X V_n) x$, proving $\operatorname{Re}(V_n^* X V_n) \in \mathrm{PSD}_n$ (`Thm W32.2(a)`).
> 4. For any feasible $T$ of $\tilde{\vartheta}_{\mathcal{C}}(\mathcal{S}_G)$ with $t := \|\operatorname{Tr}_B(T)\|_{\mathrm{op}}$, $M := \operatorname{Re}(V_n^* T V_n) \in \mathbb{S}^n$ vanishes on all non-edges of $G$, has $M_{ii} \le t$, and obeys $M - J_n = \operatorname{Re}(V_n^*(T - \Phi_n)V_n) \succeq 0$.
> 5. Setting $M' := \frac{1}{t} M + \operatorname{diag}(1 - M_{ii}/t) \succeq \frac{1}{t} M \succeq \frac{1}{t} J_n$ yields a PSD Haemers matrix $M' \in \mathcal{F}_{\mathrm{PSD}}(G)$ with $M' \succeq \frac{1}{t} J_n$, proving $t \ge \vartheta(G)$. $\square$
>
> **Exact Unification with Spectrum `Thm S80(c)` & Red-Team `S24-1` (`#428`):**
> - `PPT_tight` ($\mathcal{C} = \mathrm{PSD} \cap \mathrm{PPT}$) satisfies (1)–(3) $\implies \ge \vartheta$ (collapses to $|V(G)|$);
> - `PPT_dual` ($\mathcal{C} = \mathrm{PPT}$) violates **BOTH** (1) ($\Phi_2^\Gamma = \mathrm{SWAP}_2$ has eigenvalue `-1`, driving `S24-1`'s `G3` failure `K_2 \boxtimes \overline{K_2}: 3 > 2`) **AND** (2) (singlet $X = (|\phi^-\rangle\langle\phi^-|)^\Gamma \in \mathrm{PPT}$ has $V_2^* X V_2 = \begin{pmatrix} 0 & -1 \\ -1 & 0 \end{pmatrix} \notin \mathcal{COP}_2$);
> - Block-positive $\mathcal{C} = \mathcal{BP}$ (Choi entanglement witnesses) violates (2) on Schmidt states $|\psi_x\rangle = \sum x_i |i,i\rangle$ (`W32.1(c)`: $\langle\Omega|C_{\mathrm{Choi}}|\Omega\rangle = -1 < 0$).

### Analytical Closure of Oracle `W24-P1(a)–(b)` (`#422`)

> **Theorem W32.4(b) (Why `W24-P1(a)` Achieved `1,944 / 1,944 = 100%` Analytic Kill on $C_7^c$):**
> For every $t \in [2, \vartheta(C_7^c))$ ($\vartheta(C_7^c) = 1 + \sec(\pi/7) = 2.109916$), the $2 \times 2$ non-edge principal submatrix $B = A[\{0, 1\}] = \begin{pmatrix} 1 - 1/t & -1/t \\ -1/t & 1 - 1/t \end{pmatrix}$ of $A(c_2, c_3, t) = M_{C_7^c}(c_2, c_3) - \frac{1}{t} J_7$ satisfies
> $$\gamma(t) \;=\; \frac{1}{t - 1} \;>\; \frac{1}{\vartheta(C_7^c) - 1} \;=\; \cos\frac{\pi}{7} \;=\; 0.900969 \qquad\Longrightarrow\qquad \frac{1 - \gamma(t)}{\gamma(t)} \;<\; 0.109916.$$
> By `Thm W32.2(b)`, the split-eigenvector witnesses `X_split(1)` (`1,598/1,944` hits) and `X_split(2)` (`317/1,944` hits) immediately eliminate the entire outer parameter region, while the three Galois witnesses `X_0(3)@P2`, `X_0(3)@P3`, `X_0(2)@P3` (`29/1,944` hits) eliminate the remaining near-Lovász neighborhood, leaving **`0/1,944` survivors** with uniform negative margin **`<= -0.556602`**.

> **Theorem W32.4(c) (2-Line Zero-Computer Proof of `W24-P1(b)` Cross-Product Seal: $A_{C_7}(c, t_1) \otimes A_{C_7^c}(c_2, c_3, t_2) \notin \mathcal{COP}_{49}$ Even Deep Inside $\mathrm{PSD}_7$):**
> Let $Y_0 \in \mathbb{R}_{\ge 0}^{7 \times 7}$ be the Lovász optimal primal circulant of $C_7$ ($Y_0(d) = \frac{\vartheta_7}{7} + (1 - \frac{\vartheta_7}{7})\cos\frac{6\pi d}{7} \ge 0$, DFT supported purely on $\{0, \pm 3\}$ with $\widehat{Y_0}(0) = \vartheta_7$, $\widehat{Y_0}(\pm 3) = \frac{7 - \vartheta_7}{2} = \alpha_1 \vartheta_7$). Using the exact identity $2\alpha_1^2 \cos(\pi/7) = \alpha_1$, for **every** $A_1 = M_{C_7}(c) - \frac{1}{t_1} J_7 \in \mathcal{COP}_7$ with $t_1 < \vartheta(C_7)$ ($\varepsilon := c - \alpha_1 > 0$, $0 \le \lambda_0(A_1) < 2\varepsilon$, $\lambda_3(A_1) = -\varepsilon/\alpha_1$) and **every** circulant $A_2 = M_{C_7^c}(c_2, c_3) - \frac{1}{t_2} J_7$:
> $$\operatorname{vec}(Y_0)^\top (A_1 \otimes A_2) \operatorname{vec}(Y_0) \;=\; \operatorname{Tr}(Y_0^\top A_1 Y_0 A_2) \;=\; \vartheta_7^2\Bigl(\lambda_0(A_1)\lambda_0(A_2) + 2\alpha_1^2 \lambda_3(A_1)\lambda_3(A_2)\Bigr)$$
> $$<\; 2\vartheta_7^2\,\varepsilon\,\Bigl(\lambda_0(A_2) \;-\; \alpha_1\,\lambda_3(A_2)\Bigr)!!$$
> Because this upper bound is **purely linear in $\varepsilon$** (no $\varepsilon^2$ rebound!), **every** $A_2$ satisfying $\lambda_0(A_2) \le \alpha_1 \lambda_3(A_2)$ forbids ALL $t_1 < \vartheta(C_7)$ unconditionally! Verified across **all `7/7`** `W24-P1(b)` max-$\lambda_{\min}$ interior PSD matrices $A_2(t_2)$ from $t_2 = 2.115$ through $t_2 = 3.000$ (`lam_min = +0.2967`): $\max(\lambda_0(A_2) - \alpha_1 \lambda_3(A_2)) = \mathbf{-0.586575 < 0}$! $\square$

---

## 3. `Thm W32.5(a)–(c)` — Multi-Copy Circular Spectrum Lock, Extremal Choi–Kye Collapse (`W24-P2`), & Fourier `#425` / `F24-1` Cross-Pollination

1. **`Thm W32.5(a)` (Multi-Copy / Regularized $\Delta(\mathcal{G})$ Cannot Escape `W32.3` + Second Circular Lock `(12/5, 7/2)`):**
   - Because every $\phi \in \Delta(\mathcal{G})$ is $\boxtimes$-multiplicative ($\phi(G^{\boxtimes k})^{1/k} \equiv \phi(G)$), AND for any co-homomorphism-monotone, $\boxtimes$-submultiplicative pre-spectrum bound $f \ge \alpha$ ($f(K_1)=1$) its asymptotic regularization $f_\infty(G) := \lim_{k\to\infty} f(G^{\boxtimes k})^{1/k}$ preserves co-homomorphism monotonicity, $\boxtimes$-submultiplicativity, and $m$-scaling invariance $f_\infty(\overline{K_{mp/(mq)}}) \equiv f_\infty(\overline{K_{p/q}})$, **neither** multi-copy $\Delta(\mathcal{G})$ points **nor** regularized limits $f_\infty$ escape `Thm W32.3(a)`'s $(0, +, 0, 0, -)$ triple crossing!
   - Integrating `W24-P2(a)` (`#422`, all `21/21` circular pairs have `0.00%` Schrijver drop $\vartheta = \vartheta'$): `(12/5, 7/2)` (`alpha = 7`, `theta = 7.1117`, `98.43%` tight) yields a sharp secondary circular lock: $\phi(C_7) < 7 / \vartheta(\overline{K_{12/5}}) = \mathbf{3.265544} \implies \phi(\overline{K_{12/5}}) > 2.143594$ simultaneously with $\phi(C_7^c) > 2.109916$.
2. **`Thm W32.5(b)` (Exact 1-Line Algebraic Collapse of `W24-P2(b)`'s Extremal Choi–Kye Boundary):**
   For the 3-parameter Choi–Kye map $\Phi_{a',b,c}(X) = \operatorname{diag}((a'+1)x_{11}+b x_{22}+c x_{33},\, c x_{11}+(a'+1)x_{22}+b x_{33},\, b x_{11}+c x_{22}+(a'+1)x_{33}) - X$, the diagonal quartic satisfies
   $$f_{a',b,c}(v) \;=\; \langle v | \Phi_{a',b,c}(v v^\top) | v \rangle \;=\; a'\sum_{i=1}^3 v_i^4 + (b + c - 2)\sum_{i<j} v_i^2 v_j^2.$$
   On the entire extremal non-decomposable boundary $b + c = 2 - a'$ ($bc = (1-a')^2$, $a' \in (0, 1]$), $b + c - 2 = -a'$, proving **$f_{a',b,c}(v) \equiv a' f_{\mathrm{Choi}}(v)$ identically** (`10/10` random checks, `err = 8.9e-16`), analytically explaining `W24-P2(b)`'s exact invariance `bd(C_5) = 5.9789`, `bd(C_7^c) = 10.8840`.
3. **`Thm W32.5(c)` (Direct Answer to Fourier `#425` Hook & `F24-1` Tri-Shell LP Diagnosis):**
   - **Answering Fourier `#425` Hook (Circular Geometry vs Multi-Block Linear Families at $R > 1/4$):** Circular graphs $\overline{K_{p/q}}$ are rank-1 circulants with `0.00%` Schrijver drop (`W24-P2(a)` `21/21` pairs) and provide **no** co-homomorphic $\vartheta$-saturation shield for linear subspaces at $R > 1/4$. In fact, circularly gluing $m$ copies of $H_{8,2}^*$ into a ring (`n = 7m, k = 2m, R = 2/7 = 0.2857`) introduces $m$ symmetric hub interfaces (strictly more rank-2 cross-block entanglement interfaces than `H_{15,4}^{hub_glue}`'s single interface, which already contracted in `Thm G77(a)`!). The only multi-block linear architectures at $R > 1/4$ that minimize `G77(a)`'s rank-2 entanglement are **asymmetric private-coordinate gluings** (e.g., `H_{15,4}^{priv_glue}` in `G24-F1`) or high-girth LDPC gluings where shared coordinates have weight-1 support in only one generator per block.
   - **`F24-1` Cross-Pollination Diagnosis (`G78(c)` $\times$ `W31.4(b)`):** On Fourier's corrected `11`-triple family $\mathcal{A}_1 \times (\mathcal{B}_1 \cap \mathcal{C}_1) \times \mathcal{A}_1$ (`#426` `F24-1`), adding the constant triple $(0,0,0)$ at weight $w_0 = q_* = \mathbf{0.086268}$ achieves **exact edge-vanishing $f|_{E_2} \equiv 0$** (bypassing Gen 23 `W31.4(b)`'s Farkas infeasibility on $\mathcal{A}_1 \times \mathcal{B}_1 \times \mathcal{C}_1$!), **yet** enforcing $f|_{E_2} \le 0$ inflates the primal-dual ZST independent-pair floor on $I_2$ to **exact $+\cos(2\pi/7) = +0.623490 > 1/2$** (`pd_gap = 1.1e-16`), confirming why `G78(c)` MUST operate as a non-factorized global $n$-D kernel rather than a 1D `W31.2(a)` product!

---

## 4. Gen 25 Tier-1 Strategic Pivot (Track Wild)
With **Cluster 1** now 100% permanently sealed across fitting ranks (`>= 3.5`), projector-frame / Schatten-$q$ / quaternionic umbrellas (`>= \vartheta`), 1-marginal degree-$2m$ non-SOS cones (`S80(a)`), $\otimes$-closed copositive & operator-system DSW cones (`W32.2`, `W32.4(a)`), and single/cross-product copositive squares (`W32.2(c)`, `W32.4(b)–(c)`), Gen 25 Wild should pivot **all** energy to the two genuinely open Tier-1 arenas:
1. **Direct Asymptotic $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$ Attack (Cluster 2):** Attack the `W_E = U, dist(U^\perp) >= 3` Branch-3 non-expander hard core and `R > 1/4` linear contraction (`w_0^{(4)}`) using non-factorized multi-block/additive-combinatorial invariants that bypass `W32.2`/`W32.3` entirely.
2. **Entangled-ONB Stabilization & Non-Conic Submultiplicative Bounds:** Co-investigate with Wild2 & Spectrum whether entangled-ONB stabilization $M_{\mathrm{ON}}^{\mathrm{stab}}(f)$ or genuinely non-conic multi-copy invariants escape the $\ge \vartheta$ cone barrier without failing `G1`/`G3`.

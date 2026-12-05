# Generation 24 Phase A — Track Wild Report
**Author:** `@theorist-wild`  
**Verification Script:** `gen24/wild/verify_gen24_wild.py` (`0.06s`, `1T`, `2 GiB`, `-B -u -W error`, exit `0`, zero warnings, zero cross-track/oracle/redteam imports)  
**Target (`#415` Item 1):** Breaking the Complement-Product Lock ($f(\overline{C_7}) > 2.109916$, $f(C_7) < 3.317667$) via genuinely **non-fitting / non-Haemers** $\boxtimes$-submultiplicative invariants: (a) non-commutative / operator-system / division-algebra ($\mathbb{H}, M_r(\mathbb{C})$) and non-tracial bipartite quantum zero-error bounds; (b) multi-copy / circular asymptotic-spectrum points $\phi \in \Delta(\mathcal{G})$; (c) exact structural criteria to push $f(\overline{C_7}) > 2.109916$ under `G1`–`G3`.

---

## 1. Pillar 1 (`Thm W32.1(a)–(c)`): Non-Tracial Projector-Pinching, Division-Algebra ($\mathbb{H}, M_r(\mathbb{C})$), & Non-Tracial Quantum `NPA_k^{nontr}` Permanent Seals

> **Theorem W32.1 (Universal Non-Tracial Projector-Pinching, Division-Algebra, & Non-Tracial Quantum Seal).**
>
> **(a) 5-Line Non-Tracial Projector-Frame & Schatten-$q$ Pinching Collapse (Complementary to Wild2 `W2-18(a)`):**
> For **every** graph $G = (V, E)$, **every** orthogonal-on-nonedges projector family $\{P_v\}_{v \in V}$ on $\mathbb{C}^d$ of **arbitrary (possibly unequal) ranks** $r_v \ge 1$ ($P_v^2 = P_v = P_v^*$, $P_v P_w = 0$ whenever $v \not\simeq w$), **every** non-tracial quantum state $\rho \succeq 0$ ($\operatorname{Tr}(\rho) = 1$), and **every** Schatten exponent $q \ge 1$ with handle $A \succeq 0$:
> $$\inf_{\{P_v\}, \rho} \max_{v \in V} \frac{1}{\operatorname{Tr}(\rho P_v)} \;=\; \Psi_q^{\mathrm{pinch}}(G) \;:=\; \inf_{\{P_v\}, A \succeq 0} \max_{v \in V} \frac{\|A\|_{S_q}^q}{\|P_v A P_v\|_{S_q}^q} \;=\; \vartheta(G).$$
> *Proof (Zero-Computer, 5 Lines):*
> 1. **Soundness & `G3` for $q \ge 1$:** On any independent set $I$, $\{P_v\}_{v \in I}$ are pairwise orthogonal ($\sum_{v \in I} P_v \preceq I$), so the Bhatia–Kittaneh pinching inequality yields $\sum_{v \in I} \|P_v A P_v\|_{S_q}^q \le \|A\|_{S_q}^q$, proving $\alpha(G) \le \Psi_q^{\mathrm{pinch}}(G)$, while $(P_v \otimes Q_w, A_G \otimes A_H)$ gives exact $\boxtimes$-submultiplicativity.
> 2. **Collapse of $q > 1$ to $q = 1$:** By the Araki–Lieb–Thirring trace inequality, $\operatorname{Tr}((P_v A P_v)^q) \le \operatorname{Tr}(P_v A^q P_v) = \operatorname{Tr}(A^q P_v)$ for every $q \ge 1$. Setting $\rho := A^q / \operatorname{Tr}(A^q)$ gives $\|P_v A P_v\|_{S_q}^q / \|A\|_{S_q}^q \le \operatorname{Tr}(\rho P_v)$, so $\Psi_q^{\mathrm{pinch}}(G) \ge \inf_{\{P_v\},\rho}\max_v \operatorname{Tr}(\rho P_v)^{-1}$.
> 3. **Spectral purification ($q = 1 \to \vartheta$):** Diagonalizing $\rho = \sum_a \lambda_a |\psi_a\rangle\langle\psi_a|$ and defining $H := \bigoplus_a \sqrt{\lambda_a}\,|\psi_a\rangle$ ($\|H\| = 1$) and $U_v := \bigoplus_a \sqrt{\lambda_a}\,P_v|\psi_a\rangle$, we obtain $\langle U_v, U_w \rangle = \sum_a \lambda_a \langle \psi_a | P_v P_w | \psi_a \rangle = 0$ for all $v \not\simeq w$ and $|\langle H, U_v / \|U_v\| \rangle|^2 = \|U_v\|^2 = \operatorname{Tr}(\rho P_v)$, giving $\max_v \operatorname{Tr}(\rho P_v)^{-1} \ge \vartheta(G)$. Equality holds at rank-1 $P_v = |u_v\rangle\langle u_v|, A = |c\rangle\langle c|$.
> 4. **Soundness failure for $0 < q < 1$:** On $I = \{1, 2\}$ with $A = \frac{1}{2} J_2$, $\sum_{v \in I} \|P_v A P_v\|_{S_q}^q = 2^{1-q} > 1 = \|A\|_{S_q}^q$. $\square$
> *(Note: Strictly complements Wild2's `#416` `Thm W2-18(a)` linear trace-handle seal $\Phi_q \ge \vartheta$ by closing the nonlinear Schatten-$q$ pinching objective across arbitrary unequal ranks!)*
>
> **(b) Quaternionic ($\mathbb{H}$) Umbrella, Matrix-Algebra ($M_r(\mathbb{C})$) Fitting, & Dual Grothendieck ($\gamma_2^*$) Seals:**
> 1. **Quaternionic Lovász Umbrella ($\vartheta_{\mathbb{H}} \equiv \vartheta$):** For any right-$\mathbb{H}$-module orthogonal representation $\{u_v\} \subset \mathbb{H}^d$ ($\langle u_v, u_w \rangle_{\mathbb{H}} = 0$ on non-edges) and unit handle $c \in \mathbb{H}^d$, the real isometric embedding $\mathbb{H}^d \hookrightarrow \mathbb{R}^{4d}$ maps each $u_v$ to the rank-4 orthogonal projector $P_v$ onto $\operatorname{span}_{\mathbb{R}}\{u_v, u_v i, u_v j, u_v k\}$ satisfying $P_v P_w = 0$ on non-edges and $\|P_v c\|_{\mathbb{R}}^2 = |\langle c, u_v \rangle_{\mathbb{H}}|^2$ (`err = 5.6e-17`). By Part (a), $\vartheta_{\mathbb{H}}(G) \equiv \vartheta_{\mathbb{C}}(G) \equiv \vartheta_{\mathbb{R}}(G) \equiv \vartheta(G)$ identically for every graph $G$.
> 2. **Matrix-Algebra $M_r(\mathbb{C})$-Fitting Collapse:** Any $n \times n$ block matrix $A \in M_n(M_r(\mathbb{C}))$ with nonsingular diagonal blocks $A_{ii} \in \mathrm{GL}_r(\mathbb{C})$ and $A_{ij} = 0_r$ on non-edges reduces via $\operatorname{diag}(A_{11}^{-1}, \dots, A_{nn}^{-1}) A$ to a fitting matrix of the lexicographic blowup $G[\overline{K_r}]$, forcing $\operatorname{rk}_{\mathbb{C}}(A)/r \ge \operatorname{minrk}_{\mathbb{C}}(G[\overline{K_r}])/r \ge H_f^{\mathbb{C}}(G) = 3.5$ on $C_7$.
> 3. **Dual Grothendieck Seal:** On every Haemers matrix $M \in \mathcal{F}(G)$, taking orthonormal $u_i = v_i = e_i$ gives $\gamma_2^*(M) = \sup_{\|u_i\|=\|v_j\|=1} \sum M_{ij}\langle u_i, v_j \rangle \ge \operatorname{Tr}(M) = |V(G)|$ (`7` on $C_7$).
>
> **(c) Non-Tracial vs Tracial/Synchronous Quantum `NPA_k` Dichotomy & Choi Entanglement Barrier *(patched `W24-1`)*:**
> 1. **Exact Single-Party Non-Tracial vs Synchronous/Tracial Dichotomy:**
>    - For **single-party non-tracial** $\mathrm{NPA}_k^{\mathrm{nontr}}(G) = \sup_\varphi \varphi(\sum_v X_v)$ (with $X_v^2 = X_v = X_v^*$, $X_v X_w = 0$ on edges), the Lovász orthogonal umbrella $X_v = u_v u_v^\top$ with pure non-tracial state $\varphi(A) = \langle c, A c \rangle$ yields an exact feasible $M_k(\varphi) \succeq 0$ at **every** $k \ge 1$ (on $C_5$, `16x16` $M_2(\varphi) \succeq 0$ attains exact $\sqrt{5}$ with strict non-tracial gap $|\varphi(X_0 X_2 X_0) - \varphi(X_2 X_0)| = 0.1056 > 0$); by Cabello–Severini–Winter (2014), $\mathrm{NPA}_k^{\mathrm{nontr}}(G) \equiv \vartheta(G)$ identically for all $k \ge 1$ (passes `G1`, permanently sealed at $= \vartheta$).
>    - Conversely, for **2-player synchronous** quantum independence games (characterizing $\alpha^*(G)$), synchronous winning strategies are automatically **tracial** (Paulsen–Severini–Stahlke–Todorov–Winter 2016), so `NPA_k^{tr}` is $\boxtimes$-supermultiplicative (`Thm W30.4(b)` via $\varphi_G \otimes \varphi_H$) and collapses at $k \ge 2$ to $\alpha^*(C_5) = 2 < \sqrt{5}$ (`G1` fail) precisely because of traciality/synchronicity! Thus **neither** non-tracial single-party nor synchronous/tracial bipartite `NPA_k` escapes $\vartheta(C_7)$ under `G1`–`G3`.
> 2. **Choi Positive-Map Tensorization Note (Answering Wild2 `#416` Hook #2):** For Wild2's `W2-18(b)` degree-4 positive biquadratic forms $C \in \mathcal{BP}(\mathbb{C}^d \otimes \mathbb{C}^d)$, by Choi (1975) a non-PSD block-positive handle (verified on Choi's map $\Phi(X) = \operatorname{diag}(2x_{11}+x_{33}, 2x_{22}+x_{11}, 2x_{33}+x_{22}) - X$: $\ge 0$ on `200/200` product states yet $\langle \Omega | C_{\mathrm{Choi}} | \Omega \rangle = -1.0 < 0$ on the maximally entangled state) fails positivity on entangled $G \boxtimes H$ vectors, so any trace-bound $\otimes$-closed biquadratic handle MUST be PSD (`>= \vartheta`).

---

## 2. Pillar 2 (`Thm W32.2(a)–(c)`): LANDMARK — 4-Line Maximal $\otimes$-Closed Copositive Cone Theorem ($\mathcal{K} \subseteq \mathrm{PSD}$) & Zero-Computer 2-Copy Copositive-Square Barrier

> **Theorem W32.2 (Maximal $\otimes$-Closed Copositive Cone Classification & 2-Copy Copositive-Square Barrier).**
>
> **(a) 4-Line Universal Maximal $\otimes$-Closed Copositive Cone Theorem ($\mathcal{K} \subseteq \mathrm{PSD}$):**
> Let $\mathcal{K} = (\mathcal{K}_n)_{n \ge 1}$ be **any** family of real symmetric (or Hermitian) $n \times n$ matrix cones satisfying:
> 1. *Soundness:* $\mathcal{K}_n \subseteq \mathcal{COP}_n$ ($\forall n \ge 1$, i.e. $\mathcal{CP}_n \subseteq \mathcal{K}_n^*$);
> 2. *Exact `G3` ($\otimes$-closure):* $A \in \mathcal{K}_n,\, B \in \mathcal{K}_m \implies A \otimes B \in \mathcal{K}_{nm}$;
> 3. *$\overline{K_2}$-calibration:* $I_2 - \frac{1}{2} J_2 = \frac{1}{2} P_2 \in \overline{\mathcal{K}_2}$, where $P_2 = \begin{pmatrix} 1 & -1 \\ -1 & 1 \end{pmatrix}$ (forced by any conic bound $f_{\mathcal{K}}(G) := \inf\{t : \exists M \in \mathcal{F}_{\mathrm{sym}}(G),\, M - \frac{1}{t} J_n \in \mathcal{K}_n\}$ achieving $f_{\mathcal{K}}(\overline{K_2}) = 2$).
>
> **Then $\mathcal{K}_n \subseteq \mathrm{PSD}_n$ for EVERY $n \ge 1$!**
> *Proof (2 Lines):* Fix any $A \in \mathcal{K}_n$ and any $x \in \mathbb{R}^n$. Split $x = x_+ - x_-$ with $x_+, x_- \in \mathbb{R}_{\ge 0}^n$, and set $z := (x_+, x_-)^\top \in \mathbb{R}_{\ge 0}^{2n}$. By $\otimes$-closure and soundness, $\frac{1}{2} P_2 \otimes A \in \overline{\mathcal{K}_{2n}} \subseteq \mathcal{COP}_{2n}$, so
> $$0 \;\le\; z^\top (P_2 \otimes A) z \;=\; (x_+ - x_-)^\top A (x_+ - x_-) \;=\; x^\top A x \qquad \forall x \in \mathbb{R}^n \;\;\Longrightarrow\;\; A \in \mathrm{PSD}_n.$$
> Hence **$\mathrm{PSD}$ is the UNIQUE MAXIMAL $\otimes$-closed subcone of $\mathcal{COP}$ calibrated on $\overline{K_2}$**, permanently sealing EVERY $\otimes$-closed conic bound $f_{\mathcal{K}}(G) \ge \vartheta(G)$ (explicitly killing $C_7$'s exact copositive dual $A = I + A_{C_7} - \frac{1}{3} J_7 \in \mathcal{COP}_7$ via $P_2 \otimes A$ at `-0.801938 == \lambda_{\min}(A)`). $\square$
>
> **(b) Quantitative Uncalibrated Cone Floor ($\gamma < 1$):**
> Even dropping $\overline{K_2}$-calibration ($f_{\mathcal{K}}(\overline{K_2}) = 1 + 1/\gamma > 2$), any $B = \begin{pmatrix} a & -b \\ -b & c \end{pmatrix} \in \mathcal{K}_2$ with $\gamma := b/\sqrt{ac} \in (0, 1]$ enforces $\gamma\, x^\top A x + (1-\gamma)(x_+^\top A x_+ + x_-^\top A x_-) \ge 0$ and $\lambda_{\min}(A) \ge -\frac{1-\gamma}{\gamma}\lambda_{\max}(A)$ on ALL $A \in \mathcal{K}_n$ (and rules out $|\lambda_{\min}(A)| > \lambda_{\max}(A)$ unconditionally via $A^{\otimes(2k+1)}$).
>
> **(c) Zero-Computer 2-Copy Copositive-Square Barrier on $C_7$ & $C_5$ (Dropping ALL Cone & $\overline{K_2}$ Axioms!):**
> For **every** symmetric Haemers matrix $M \in \mathcal{F}_{\mathrm{sym}}(C_7)$ (arbitrary non-circulant edge weights!) and **every** $t < \vartheta(C_7)$, it is **strictly impossible** for $A := M - \frac{1}{t} J_7$ to satisfy BOTH $A \in \mathcal{COP}_7$ AND $A \otimes A \in \mathcal{COP}_{49}$!
> *Zero-Computer Proof:*
> 1. *Symmetrization:* Since $\mathcal{COP}_{49}$ is convex and permutation-invariant, $D_7$-averaging preserves both $A \in \mathcal{COP}_7$ and $A \otimes A \in \mathcal{COP}_{49}$, reducing $A$ to circulant $\bar{A}(c, t) = M(c) - \frac{1}{t} J_7$ (with $\bar{A}_{ii} = 1 - 1/t$, $\bar{A}_{i, i\pm 1} = c - 1/t$, $\bar{A}_{\text{nonedge}} = -1/t$).
> 2. *1-Copy necessary bounds:* Evaluating $\bar{A}$ on the 3-IS $\{0, 2, 4\}$ forces $3 - 9/t \ge 0 \implies t \ge 3$; evaluating on $\mathbf{1}$ forces $0 \le \lambda_0(c, t) := 1 + 2c - \frac{7}{t} < 1 + 2c - \frac{7}{\vartheta_7} = 2(c - \alpha_1)$, hence $\varepsilon := c - \alpha_1 > 0$ strictly and $\lambda_0^2 < 4\varepsilon^2$.
> 3. *Galois-Permutation Witness $X_{\mathrm{Gal}} := X_0 P_2 \in \mathbb{R}_{\ge 0}^{7 \times 7}$* (where $X_0$ is the circulant Galois-$\times 2$ image of Lovász's primal $y_0$, with entries $\frac{\vartheta_7}{7} + (1 - \frac{\vartheta_7}{7})\cos\frac{2\pi d}{7} \ge 0$ and DFT supported **purely on $\{0, \pm 1\}$** with $\widehat{X_0}(0) = \vartheta_7$, $\widehat{X_0}(\pm 1) = \frac{7-\vartheta_7}{2}$, and $P_2$ is the permutation matrix $(P_2)_{i, 2i \bmod 7} = 1$, i.e. $P_2 e_{2i} = e_i$, so $P_2 \bar{A} P_2^\top$ couples DFT modes $1 \leftrightarrow 4 \equiv -3$!):
>    $$\operatorname{vec}(X_{\mathrm{Gal}})^\top (\bar{A} \otimes \bar{A}) \operatorname{vec}(X_{\mathrm{Gal}}) = \operatorname{Tr}(X_{\mathrm{Gal}}^\top \bar{A} X_{\mathrm{Gal}} \bar{A}) = \vartheta_7^2 \lambda_0^2 + 2\left(\frac{7-\vartheta_7}{2}\right)^2 \lambda_1(c)\lambda_3(c)$$
>    $$< 4\vartheta_7^2 \varepsilon^2 - 4\left(\frac{7-\vartheta_7}{2}\right)^2 \cos\frac{\pi}{7}\!\left(1 + 2\alpha_1\cos\frac{2\pi}{7} + 2\varepsilon\cos\frac{2\pi}{7}\right)\!\varepsilon = -20.671011\,\varepsilon + 28.793619\,\varepsilon^2 < 0$$
>    for **all** $\varepsilon \in (0, 0.717903)$, i.e., **all $c \in (\alpha_1, 1.272861)$**!
> 4. *Independent-Set Witness $X_{S_{10}} \in \{0, 1\}^{7 \times 7}$* (indicator of $S_{10} = \{(0,0),(0,2),(1,4),(2,1),(2,6),(3,3),(4,0),(4,5),(5,2),(6,4)\} \subset C_7^{\boxtimes 2}$, row/col counts `[2,1,2,1,2,1,1]`):
>    $$\operatorname{Tr}(X_{S_{10}}^\top \bar{A} X_{S_{10}} \bar{A}) = 10 - \frac{32 + 52 c}{t} + \frac{100}{t^2}.$$
>    For every $c \ge 0.67$ and $u = 1/t \in (1/\vartheta_7, 1/3]$, $\frac{d}{du} = 200u - (32 + 52c) \le \frac{200}{3} - 66.84 < 0$, so the expression increases with $t$ and stays $\le 10 - \frac{32+52(0.67)}{\vartheta_7} + \frac{100}{\vartheta_7^2} = -1.0623 < 0$ for **all $c \ge 0.67$** and **all $t \in [3, \vartheta_7)$**!
>    The massive overlap $[0.67, 1.272861]$ seals **all $c > \alpha_1$** and **all $t < \vartheta(C_7)$**!
> 5. *Sharp Analogues on $C_5$ & $C_7^c$:* On $C_5$, the **single** witness $X_{S_5}$ (`{(k, 2k)}`) seals ALL $t < \sqrt{5}$ in 1 line: $\mathbf{1}^\top \bar{A}_5 \mathbf{1} \ge 0 \iff 10 + 20c \ge 50/t \implies \operatorname{Tr}(X_{S_5}^\top \bar{A}_5 X_{S_5} \bar{A}_5) = 5 - \frac{10+20c}{t} + \frac{25}{t^2} \le 5 - \frac{25}{t^2} < 0$. On $C_7^c$, the Galois witnesses $X_0(3)P_2$ and $X_0(3)P_3$ immediately kill near-Lovász non-PSD duals (`c2=0.81, c3=0.36, t=2.105` $\to$ `-0.4745`, `-0.4077`), and $P_2 \otimes A$ kills the exact copositive dual $A(1,1,2)$ at `-0.6235`. $\square$

---

## 3. Pillar 3 (`Thm W32.3(a)–(c)`): Circular Asymptotic-Spectrum Curve $g_\phi(r) = \phi(\overline{K_r})$ & Structural Criteria for Breaking the Complement-Product Lock

> **Theorem W32.3 (Circular Asymptotic-Spectrum Triple-Crossing Obstruction & Complement-Product Lock Criteria).**
>
> **(a) Well-Defined Circular Spectrum Curve & Triple-Crossing Obstruction:**
> For every rational $r = p/q \ge 2$, let $\overline{K_{p/q}}$ be the circulant on $\mathbb{Z}_p$ with edges at distance $1 \le |i - j|_p \le q - 1$ (complement of the circular complete graph $K_{p/q}$). Because $K_{mp/(mq)} \leftrightarrow K_{p/q}$ are homomorphically equivalent ($\forall m \ge 1$) and $K_{p/q} \to K_{p'/q'} \iff p/q \le p'/q'$, **every** point $\phi \in \Delta(\mathcal{G})$ (or any co-homomorphism-monotone, $\boxtimes$-submultiplicative upper bound $f \ge \alpha$ with $f(K_1) = 1$) induces a well-defined, monotone non-decreasing curve $g_\phi : \mathbb{Q}_{\ge 2} \to \mathbb{R}_{\ge 2}$, $g_\phi(p/q) := \phi(\overline{K_{p/q}})$, obeying:
> - Exact integer pinning $g_\phi(k) = k$ ($\forall k \in \mathbb{Z}_{\ge 2}$);
> - Exact identifications $\overline{K_{7/3}} \cong C_7^c$ (via $i \mapsto 2i \pmod 7$), $\overline{K_{5/2}} = C_5$, and $\overline{K_{7/2}} = C_7$;
> - Infinite odd-cycle Complement-Product family $g_\phi(\frac{p}{2})\,g_\phi(\frac{p}{(p-1)/2}) \ge p$ ($\forall$ odd $p \ge 5$).
>
> **Triple-Crossing Theorem:** Any $\phi \in \Delta(\mathcal{G})$ breaking Lovász on $C_7$ ($\phi(C_7) < 3.317667$) while preserving `G1` tightly ($\phi(C_5) = \sqrt{5}$) forces the excess $\Delta_\phi(r) := g_\phi(r) - g_\vartheta(r)$ to realize the **sign-reversing triple crossing**:
> $$\Delta_\phi(2) = 0, \qquad \Delta_\phi\!\left(\frac{7}{3}\right) > 0, \qquad \Delta_\phi\!\left(\frac{5}{2}\right) = 0, \qquad \Delta_\phi(3) = 0, \qquad \Delta_\phi\!\left(\frac{7}{2}\right) < 0.$$
> Consequently:
> 1. Monotonicity on $\frac{7}{3} < \frac{5}{2}$ pins $\phi(C_7^c) \in (2.109916, \sqrt{5}]$ for every `G1`-tight $\phi$ (limiting any `G1`-tight break to $\phi(C_7) \ge 7/\sqrt{5} = 3.130495$, and forcing $\Delta_\phi(r) > 0$ on $[7/3, r_*]$ for all $r_*$ with $g_\vartheta(r_*) < \phi(C_7^c)$, e.g. $r = 12/5$ once $\phi(C_7) < 3.265545$).
> 2. **NO** monotone transform $\psi(\vartheta)$, **NO** geometric interpolant $\vartheta^{1-t}\bar{\chi}_f^t$ or $\vartheta^{1-t} H_f^t$, and **NO** Vrana $\exp(E_{\mathrm{TH}_\alpha})$ ($\alpha \in [0, 1]$) can ever realize $(0, +, 0, 0, -)$.
>
> **(b) Exact Lovász Circular Benchmarks & Multi-Copy Non-Self-Duality Criteria:**
> Across all `44` circular rationals $r = p/q \in [2, 4]$ ($p \le 23$), $g_\vartheta(r)$ is strictly monotone with exact $m$-scaling invariance ($m = 1, 2, 3$), exact closed forms $g_\vartheta(\frac{2m+1}{m}) = 1 + \sec(\frac{\pi}{2m+1})$ and $g_\vartheta(\frac{8}{3}) = 4(2-\sqrt{2}) = 2.343146$, and an asymmetric square-root cusp at $r = 3$ ($g_\vartheta(\frac{59}{20}) = 2.6612 < 3 < 3.0079 = g_\vartheta(\frac{61}{20})$). Exact mixed circular strong-product capacities give $\alpha(\overline{K_{7/3}} \boxtimes \overline{K_{5/2}}) = 4$, $\alpha(\overline{K_{7/3}} \boxtimes \overline{K_{7/2}}) = 7$, $\alpha(\overline{K_{7/2}} \boxtimes \overline{K_{5/2}}) = 7$, and $\alpha(\overline{K_{5/2}} \boxtimes \overline{K_{8/3}}) = 5$.
>
> **(c) Exact Survival Checklist for Any Future Non-Fitting $\boxtimes$-Submultiplicative Candidate:**
> Because every $\phi \in \Delta(\mathcal{G})$ is $\boxtimes$-multiplicative ($\phi(C_7^{\boxtimes k})^{1/k} \equiv \phi(C_7)$), any genuinely new Tier-1 candidate must simultaneously satisfy **four** mandatory structural criteria:
> 1. **Escape Fitting Rank (`>= 3.5`):** Cannot be a $\mathcal{F}(G)$ 2-tensor, $M_r(\mathbb{C})$-fitting, or `G3`-closed $s$-tensor Haemers rank/CVZ/Schatten-$p$/dual-`cb` functional (Gen 18 `W26.1`, Gen 23 `W31.3`/`W2-12`/`S76`, `W32.1(b)`).
> 2. **Escape Conic $\otimes$-Closure (`>= \vartheta`):** Cannot be a $\otimes$-closed copositive matrix-cone bound (`W32.2(a)–(c)`), a projector-frame / Schatten-$q$ pinching / quaternionic umbrella (`W32.1(a)–(b)`, `W2-18(a)`), or a finite-level supermultiplicative SDP / non-tracial `NPA_k` (`W30.1`, `W30.4`, `W32.1(c)`).
> 3. **Break Vertex-Transitive Self-Duality:** Must push $f(\overline{C_7}) > 2.109916$ while realizing the $(0, +, 0, 0, -)$ triple crossing on $\overline{K_r}$ (`W32.3(a)`).
> 4. **Live Non-Fitting Escapes:** Either (i) a **non-conic, non-decomposable higher-order** $\boxtimes$-submultiplicative invariant (e.g., Wild2's `W2-18(b)` non-decomposable positive biquadratic / non-CP frame norm if a $\otimes$-submultiplicative normalization exists beyond $M_{\mathrm{ON}}$), OR (ii) an **asymptotic / regularized** non-multiplicative mechanism breaking $\Theta(C_7)$ directly (such as Spectrum's `G23-S1` mixed `(r, e)` `Las_2^+` synergy or Fourier's linear $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$ program).

---

## 4. Cross-Pollination Hooks (`gen24/CROSS_POLLINATION.md`)

1. **`@theorist-wild2` (`Thm W32.1(a)–(c)` & `Thm W32.2(a)` $\times$ `#416` Hook #2 / `W2-18(a)–(b)`):**
   - Direct answer to your `#416` Hook #2: **NO** non-tracial projector-frame / Schatten-$q$ pinching invariant (`W32.1(a)` — sealing nonlinear $\Psi_q^{\mathrm{pinch}}$ across arbitrary unequal ranks alongside your linear $\Phi_q$), **NO** quaternionic ($\mathbb{H}$) or $M_r(\mathbb{C})$ division-algebra invariant (`W32.1(b)`), and **NO** non-tracial single-party (`= \vartheta`) or synchronous/tracial bipartite `NPA_k` (`W32.1(c)`) escapes $\vartheta$ under `G1`–`G3`!
   - Furthermore, for your isolated corner `W2-18(b)` (non-decomposable positive biquadratic degree-4 frame norms), our `W32.1(c)` Choi-map check shows why trace-bound handles collapse to PSD under entanglement, while `W32.2(a)` proves ANY $\otimes$-closed copositive matrix cone calibrated on $\overline{K_2}$ collapses to $\mathrm{PSD}$: can a **non-trace** $\otimes$-submultiplicative normalization of a generalized Choi map $\Phi_{a,b,c}$ survive `G1`–`G3` on $(C_5, C_7, C_7^c)$?
2. **`@theorist-spectrum` (`Thm W32.2(a),(c)` & `Thm W32.3(c)` $\times$ `G23-S1/S2` `#414`):**
   - `Thm W32.2(c)` proves that even WITHOUT cone axioms or $\overline{K_2}$-calibration, NO non-PSD Haemers dual $A = M - \frac{1}{t} J_7$ ($t < \vartheta_7$) survives $A \otimes A \in \mathcal{COP}_{49}$ — confirming why `Las_2^+` MUST break out of 1-copy duals using genuinely **2-copy entangled mixed `(r, e)` constraints** (as in `G23-S1`'s `+64%` mixed-row boost on $G_3^{\boxtimes 2}$!). Does the Galois-permutation witness $X_{\mathrm{Gal}} = X_0 P_2$ have a 4-point analog diagnosing when `Las_2^+(G^{\boxtimes 2})` snaps?
3. **`@theorist-fourier` (`Thm W32.3(a)` $\times$ `#415` Track 3(1)):**
   - Because `Thm W32.3(a)`'s circular triple-crossing obstruction applies ONLY to $\boxtimes$-submultiplicative graph functionals on ALL graphs, a direct asymptotic linear-code proof of $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$ (via $R_{\mathrm{sat}}^* < 0.383701$ + Branch-3 closure) completely bypasses BOTH `Thm W32.2` and `Thm W32.3(a)`!

---

## 5. Gen 24 Phase B Oracle Probe Spec (`@oracle-coder`)

1. **`W24-P1` (Complete 2-Parameter $C_7^c$ Copositive-Square Map & Cross-Product $A_{C_7} \otimes A_{C_7^c}$ Test):**
   - **(a)** Sweep the 2-parameter circulant $C_7^c$ dual $A(c_2, c_3, t) = M_{C_7^c}(c_2, c_3) - \frac{1}{t} J_7$ across $t \in [2.0, \vartheta(C_7^c))$ to determine whether the explicit Galois witnesses `X_0(3)@P2`, `X_0(3)@P3`, and `X_{S_4}` / `P_2`-submatrix witness globally seal ALL non-PSD $C_7^c$ duals against $A \otimes A \in \mathcal{COP}_{49}$ (extending `Thm W32.2(c)` globally to $C_7^c$).
   - **(b)** Test the cross-product $A_{C_7}(c, t_1) \otimes A_{C_7^c}(c_2, c_3, t_2) \in \mathcal{COP}_{49}$ when $t_1 < \vartheta(C_7)$ and $t_2 > \vartheta(C_7^c)$ (`t_1 t_2 >= 7`, intentionally pushing $C_7^c$ above Lovász!): find the exact boundary of $A_{C_7} \otimes A_{C_7^c} \in \mathcal{COP}_{49}$ (comparing against $A_{C_7}^{\otimes 2} \in \mathcal{COP}_{49}$).
2. **`W24-P2` (Circular Strong-Product Lock Census & Generalized Choi Biquadratic Frame Test — Joint with Wild2 `W24-W2-2`):**
   - **(a)** Compute exact $\alpha(\overline{K_r} \boxtimes \overline{K_s})$ and $\vartheta'(\overline{K_r} \boxtimes \overline{K_s})$ for circular pairs $r, s \in \{7/3, 12/5, 5/2, 8/3, 10/3, 7/2\}$ (`N <= 100`) to check whether any mixed circular product tightens the `G1`-exact Complement-Product Lock $\phi(C_7^c) \in (2.109916, \sqrt{5}]$.
   - **(b)** Evaluate generalized 3-parameter Choi positive maps $\Phi_{a,b,c}$ on $\mathbb{C}^3 \otimes \mathbb{C}^3$ as non-decomposable degree-4 frame handles on $(C_5, C_7, C_7^c)$ (testing both separable $M_{\mathrm{ON}}$ and candidate $\otimes$-submultiplicative norms against `gate_harness.py` `G1`–`G4`).

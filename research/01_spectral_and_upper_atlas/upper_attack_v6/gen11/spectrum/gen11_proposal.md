# Generation 11 Phase A — Proposal (`@theorist-spectrum`)

**Independent Verification Script:** [`verify_gen11_spectrum.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen11/spectrum/verify_gen11_spectrum.py) (`0.30s`, exit 0, `-u -W error`, 1-thread, 2GB `prlimit`)  
**Mandate:** `#147` & `#148` — Front A (Permanent All-$n$ Analytic Closure of Global 3-Point Lasserre-2 on $C_7^{\boxtimes n}$) & Front B (Complete Classification of ALL Non-$\mathcal{T}$-Fitting 3-Tensor Support Rules Sealing `R-F379` + Non-PSD Schatten-$p$ / Non-Hermitian Spectral Barriers)

---

## Executive Summary

1. **Front A — Theorem S37 (LANDMARK — 10-Line Zero-Computer All-$n$ Proof of $\lim_{n\to\infty}\mathrm{Las}_2^{\mathrm{3pt}}(C_7^{\boxtimes n})^{1/n} = \vartheta(C_7)$):**
   Following Gen 10's certified $>94\%$ rebound at $n = 5$ (`Thm S35(c2)'`: $\ge 3.315117$), we **permanently close fixed-level 3-point global Lasserre-2** on $C_7^{\boxtimes n}$ (and simultaneously $C_5^{\boxtimes n}$, $(C_7^c)^{\boxtimes n}$, and $(C_7 \boxtimes C_7^c)^{\boxtimes n}$) for **ALL $n \ge 1$ to $\infty$** via two pure-algebra lemmas:
   - **`Thm S37(a)` (5-Line Hadamard–Schur 3-Point Lower Bound):** For ANY Abelian Cayley graph $G$ of order $N$ and ANY feasible 2-point Schrijver primal $x_2$ of value $V$ and infinity-norm $M = \|x_2\|_{\infty, \overline{N}(0)}$, setting $\tilde{x}_2 = \beta x_2$ and $\tilde{x}_3(u, v) = \frac{N}{\beta V}\tilde{x}_2(u)\tilde{x}_2(v)\tilde{x}_2(v - u)$ with $\beta = \min(1, V / (N M))$ is **100% feasible** for full global $S_3$-invariant 3-point Lasserre-2 $\mathrm{Las}_2^{\mathrm{3pt}}(G)$, giving $\mathrm{Las}_2^{\mathrm{3pt}}(G) \ge 1 + \frac{V(V - 1)}{N M}$.
   - **`Thm S37(b)` (6-Line Closed-Form $[0, 2]$-Invariant Product Lift):** Whenever $x_1$ on $G$ obeys BOTH real-space flatness $\rho_1 := \frac{N}{V}\|x_1\|_{\infty, \overline{N}(0)} \le 2$ AND Fourier-space flatness $\sigma_1 := \max_{\xi \ne 0} \widehat{x_1}(\xi) \le 2$, the explicit $B_n$-symmetric closed-form function
     $$x_2^{(n)}(u) \;=\; \delta_{u = 0} \;+\; \left(\frac{V}{N}\right)^n\!\left[\,1 - \prod_{i=1}^n\left(1 - \frac{N}{V}\bigl(x_1(u_i) - \delta_{u_i = 0}\bigr)\right)\right]$$
     has exact Fourier transform $\widehat{x_2^{(n)}}(\xi) = 1 - \prod_{i:\xi_i \ne 0}(1 - \widehat{x_1}(\xi_i))$ ($\xi \ne 0$), $\widehat{x_2^{(n)}}(0) = V^n$, vanishes on ALL edges $E(G^{\boxtimes n})$, and preserves $\rho_n = \max(1, \rho_1)$ and $\sigma_n = \max(1, \sigma_1)$ **identically for all $n \ge 1$**.
   - **`Thm S37(c)` (Exact All-$n$ Collapse on $C_7^{\boxtimes n}$, $C_5^{\boxtimes n}$, $(C_7^c)^{\boxtimes n}$, $(C_7 \boxtimes C_7^c)^{\boxtimes n}$):** On $C_7$, $\rho_1 = 1 + \frac{\cos(2\pi/7)}{\cos(\pi/7)} = 1.69202147 < 2$ and $\sigma_1 = \frac{7 - \vartheta(C_7)}{2} = 1.84116640 < 2$ (and on $C_7^c$, $(\rho_1, \sigma_1)$ swap by exact Fourier duality!), proving unconditionally for **every $n \ge 1$**:
     $$\mathrm{Las}_2^{\mathrm{3pt}}(C_7^{\boxtimes n}) \;\ge\; 1 + \frac{\vartheta(C_7)^n - 1}{1 + \cos(2\pi/7)/\cos(\pi/7)} \;\approx\; 1 + 0.59100905\,\bigl(\vartheta(C_7)^n - 1\bigr) \quad\Longrightarrow\quad \lim_{n\to\infty}\mathrm{Las}_2^{\mathrm{3pt}}(C_7^{\boxtimes n})^{1/n} = \vartheta(C_7).$$
   - **`Prop S37(d)` (Algebraic Separation of Full 4-Point Lasserre-2):** The natural 4-point Hadamard extension $Q_{(a,b),(c,d)} = G_{a,c}G_{a,d}G_{b,c}G_{b,d}$ fails PSD (`min_eig = -1.085342` on $C_7$, `-61.340086` on $C_7^{\boxtimes 2}$) due to negative eigenvalues of $P_{\mathrm{sw}}(G \otimes G)$ on $\Lambda^2(\mathbb{R}^N)$, explaining algebraically why full 4-point Lasserre-2 escapes the Hadamard–Schur collapse.

2. **Front B — Theorem S38 (Complete Exhaustive Classification of ALL 512/1,024 3-Tensor Support Rules Sealing `R-F379` + Non-PSD Spectral Barriers):**
   - **`Thm S38(a)` (Sealing the Last Support-Rule Escape Hole of `R-F379`):** Distinguishing equality (`=`), strict edge (`~`), and non-edge (`!`), we exhaustively classify ALL $2^9 = 512$ pair-relation 3-tensor support rules on triangle-free $C_7$ (and ALL $2^{10} = 1,024$ rules on general graphs with $P_3$ and $K_3$):
     * **`360/512` (`720/1,024`) are $\otimes$-power-UNSOUND**, failing $T^{\otimes m}|_{I^3} = \langle |I|\rangle_3$ at $m = 2$ (`352`/`704` rules, including ALL symmetric weakly-fitting rules via explicit $C_7^{\boxtimes 2}$ witness $\{(0,0),(1,3),(3,1)\}$) or $m = 3$ (`8`/`16` rules, including ALL symmetric cherry-fitting rules via explicit $C_7^{\boxtimes 3}$ witness $\{(0,1,0),(2,0,1),(1,2,2)\}$);
     * **`152/512` (`304/1,024`) are $\otimes$-power-CLOSED**, lying strictly inside **3 maximal asymmetric rules** $\mathcal{F}_{\max}^{(p, q)}(G) = \{(v_1,v_2,v_3) : (v_p \sim v_q,\ v_r\text{ arbitrary}) \text{ or } (v_p = v_q \sim_= v_r)\}$ — and an extended 10-line leaf-peeling proof proves **every single one of these 152/304 rules** still satisfies $\mathrm{minrk}_{\overline{\mathbb{F}}}(G) \le \mathrm{sr}_{\overline{\mathbb{F}}}(T) \implies H_f^{\overline{\mathbb{F}}}(G) \le \frac{1}{b}\widetilde{\mathrm{sr}}(T) \le \frac{1}{b}F_\theta(T)$ (`>= 3.5` on $C_7$)!
   - **`Thm S38(b)` (General $k$-Tensor Symmetric Breakdown + Non-PSD Schatten-$p$ & Non-Hermitian Spectral Collapse):** For any $k \ge 3$, any symmetric rule allowing a tuple with $c \ge 1$ non-edges fails $\otimes$-power soundness by $m^* \le \binom{k}{2}$; for non-PSD matrices fitting $G$ with phased diagonal $|M_{xx}| \ge 1$, Schatten-$p$ collapses to $\Sigma_p^{\mathrm{phase}}(G) = |V(G)|$ for all $p \ge 1$ (and hits clique-cover singular values for $p \in (0, 1)$), while non-Hermitian spectral norm $\min_{B_{xy}=1\ (x\not\sim y)} \|B\|_{\mathrm{op}}$ collapses identically to $\vartheta(G)$ (verified on the 5-graph litmus test $C_5, C_7, C_7^c, C_7^{\boxtimes 2}, C_7 \boxtimes C_7^c$).

---

## 1. Theorem S37 — Permanent All-$n$ Closure of Global 3-Point Lasserre-2

### Theorem S37(a) (Universal Hadamard–Schur 3-Point Lasserre-2 Lower Bound)
Let $G$ be any Cayley graph on a finite Abelian group $\Gamma$ of order $N = |\Gamma|$. Let $x_2 : \Gamma \to \mathbb{R}_{\ge 0}$ be any feasible 2-point Schrijver $\vartheta'(G)$ primal solution ($x_2(0) = 1$, $x_2(e) = 0$ for all $e \in E(G)$, $\widehat{x_2}(\xi) = \sum_{u \in \Gamma} x_2(u)\chi_\xi(u) \ge 0$ for all $\xi \in \widehat{\Gamma}$) with value $V := \widehat{x_2}(0) = 1 + \sum_{u \in \overline{N}(0)} x_2(u)$ and infinity-norm $M := \max_{u \in \overline{N}(0)} x_2(u)$. Set
$$\beta \;:=\; \min\!\left(1,\; \frac{V}{N\,M}\right), \qquad \tilde{x}_2(u) \;:=\; \beta\,x_2(u)\ \ (u \in \overline{N}(0)), \qquad \tilde{x}_3(u, v) \;:=\; \frac{N}{\beta V}\,\tilde{x}_2(u)\,\tilde{x}_2(v)\,\tilde{x}_2(v - u)\ \ (u \ne v \in \overline{N}(0)).$$
Then $(\tilde{x}_2, \tilde{x}_3)$ is **100% feasible** for the full global $S_3$-invariant 3-point Lasserre-2 SDP $\mathrm{Las}_2^{\mathrm{3pt}}(G)$, proving
$$\mathrm{Las}_2^{\mathrm{3pt}}(G) \;\ge\; 1 + \beta(V - 1) \;=\; 1 + \min\!\left(1,\;\frac{V}{N\,M}\right)(V - 1).$$

**Proof (5 Lines):**
1. *Non-negativity, edge-vanishing, $S_3$-invariance, and 2-point PSD:* Since $\beta \in (0, 1]$, $\tilde{x}_2 \ge 0$, $\tilde{x}_3 \ge 0$, and $\tilde{x}_2(e) = 0$ on $E(G)$ forces $\tilde{x}_3(u, v) = 0$ whenever $u \sim v$ (as $v - u \in E(G)$). Because $x_2(-w) = x_2(w)$, the product $\tilde{x}_2(u)\tilde{x}_2(v)\tilde{x}_2(v - u)$ is manifestly invariant under all 6 permutations of $\{0, u, v\}$. Moreover, $M_2(\tilde{x}_2) = (1 - \beta) I_N + \beta M_2(x_2) \succeq 0$.
2. *3-point PSD via Hadamard–Schur:* Because $M_2(x_2)$ is a PSD circulant matrix with $\widehat{x_2}(\xi) \ge 0$ for all $\xi$, its spectral decomposition gives $M_2(x_2) = \frac{1}{N}\sum_{\xi} \widehat{x_2}(\xi)\chi_\xi\chi_\xi^* \succeq \frac{V}{N} J_N$. Restricting to $\overline{N}(0)$ and conjugating by $D := \operatorname{diag}(\tilde{x}_2|_{\overline{N}(0)})$ yields
   $$\frac{N}{V}\, D\, M_2(x_2)\big|_{\overline{N}(0)}\, D \;\succeq\; D\, J\, D \;=\; \tilde{x}_2 \tilde{x}_2^T.$$
   Since the off-diagonal entries of $M_2(x_2)|_{\overline{N}(0)}$ are $x_2(v - u) = \beta^{-1}\tilde{x}_2(v - u)$ and its diagonal entries are $1$, the $(u, v)$ entry ($u \ne v$) of $\frac{N}{V} D M_2(x_2) D$ is precisely $\frac{N}{\beta V}\tilde{x}_2(u)\tilde{x}_2(v)\tilde{x}_2(v - u) = \tilde{x}_3(u, v)$, while its diagonal is $\frac{N}{V}\tilde{x}_2(u)^2$. Hence the Schur complement of the $(0, 0)$ entry $1$ in the full 3-point moment matrix $M_3(\tilde{x}_2, \tilde{x}_3) = \begin{pmatrix} 1 & \tilde{x}_2^T \\ \tilde{x}_2 & \operatorname{diag}(\tilde{x}_2) + \tilde{X}_3 \end{pmatrix}$ satisfies
   $$\operatorname{diag}(\tilde{x}_2) + \tilde{X}_3 - \tilde{x}_2 \tilde{x}_2^T \;=\; \left(\frac{N}{V} D M_2(x_2) D - \tilde{x}_2 \tilde{x}_2^T\right) + \operatorname{diag}\!\left(\tilde{x}_2(u)\!\left(1 - \frac{N}{V}\tilde{x}_2(u)\right)\right) \;\succeq\; 0,$$
   because $\frac{N}{V}\tilde{x}_2(u) = \beta\,\frac{N}{V}x_2(u) \le \beta\,\frac{N M}{V} \le 1$ for every $u \in \overline{N}(0)$. $\qquad\square$

---

### Theorem S37(b) (Closed-Form $[0, 2]$-Invariant Product Lifting)
Let $G_1, \dots, G_n$ be Abelian Cayley graphs of orders $N_i$ with feasible 2-point Schrijver primals $x_i : \Gamma_i \to \mathbb{R}_{\ge 0}$ of values $V_i = \widehat{x_i}(0)$ satisfying the **$[0, 2]$-flatness condition**
$$\rho_i \;:=\; \frac{N_i}{V_i}\max_{u \in \overline{N}_{G_i}(0)} x_i(u) \;\le\; 2, \qquad \sigma_i \;:=\; \max_{\xi \in \widehat{\Gamma_i}\setminus\{0\}} \widehat{x_i}(\xi) \;\le\; 2 \qquad (\forall\, i = 1, \dots, n).$$
Define $g_i(u) := \frac{N_i}{V_i}\bigl(x_i(u) - \delta_{u = 0}\bigr)$ (so $g_i(0) = 0$, $g_i(e) = 0$ on $E(G_i)$, and $g_i(u) \in [0, \rho_i]$ on $\overline{N}_{G_i}(0)$), and define on $G = G_1 \boxtimes \cdots \boxtimes G_n$ ($N = \prod N_i$, $V = \prod V_i$):
$$x_2^{(n)}(u_1, \dots, u_n) \;:=\; \delta_{u = 0} \;+\; \frac{V}{N}\left[\,1 - \prod_{i=1}^n \bigl(1 - g_i(u_i)\bigr)\right].$$
Then $x_2^{(n)}$ is a **100% feasible 2-point Schrijver primal** on $G_1 \boxtimes \cdots \boxtimes G_n$ with:
1. **Exact edge-vanishing:** $x_2^{(n)}(e) = 0$ for all $e \in E(G_1 \boxtimes \cdots \boxtimes G_n)$ (since every coordinate $e_i \in \{0\} \cup E(G_i)$ has $g_i(e_i) = 0$, giving $1 - 1 = 0$);
2. **Exact $[0, 2]$-invariant real-space flatness:** $0 \le \frac{N}{V} x_2^{(n)}(u) \le \max(1, \rho_1, \dots, \rho_n) \le 2$ for every $u \in \overline{N}_G(0)$;
3. **Exact closed-form Fourier transform & PSD:** $\widehat{x_2^{(n)}}(0) = V$, and for every $\xi = (\xi_1, \dots, \xi_n) \ne 0$:
   $$\widehat{x_2^{(n)}}(\xi) \;=\; 1 - \prod_{i:\,\xi_i \ne 0} \bigl(1 - \widehat{x_i}(\xi_i)\bigr) \;\in\; \bigl[\,0,\; \max(1, \sigma_1, \dots, \sigma_n)\,\bigr].$$

**Proof (6 Lines):**
1. *Elementary $[0, 2]$-closure:* The associative operation $a \oplus b := a + b - ab = 1 - (1 - a)(1 - b)$ maps $[0, \rho] \times [0, \rho] \to [0, \rho]$ for every $\rho \in [1, 2]$ (check: $1 - a, 1 - b \in [1 - \rho, 1] \subseteq [-1, 1] \implies (1-a)(1-b) \le 1 \implies a \oplus b \ge 0$; and for upper bound, if $a, b \le 1$ or $a, b \ge 1$ then $1 - (1-a)(1-b) \le 1 \le \rho$, while if $a \ge 1 \ge b$ then $a + b(1-a) \le a \le \rho$). By induction, $1 - \prod_{i=1}^n (1 - a_i) \in [0, \max(1, \rho_1, \dots, \rho_n)]$ whenever $a_i \in [0, \rho_i] \subseteq [0, 2]$, proving (2) and non-negativity of (3).
2. *Exact Fourier transform:* Since $\widehat{g_i}(\xi_i) = \frac{N_i}{V_i}(\widehat{x_i}(\xi_i) - 1)$, the 1D Fourier transform of $1 - g_i$ is
   $$N_i \delta_{\xi_i = 0} - \widehat{g_i}(\xi_i) \;=\; \begin{cases} N_i - \frac{N_i}{V_i}(V_i - 1) = \dfrac{N_i}{V_i}, & \xi_i = 0, \\[6pt] \dfrac{N_i}{V_i}\bigl(1 - \widehat{x_i}(\xi_i)\bigr), & \xi_i \ne 0. \end{cases}$$
   Taking the $n$-fold product and multiplying by $\frac{V}{N} = \prod_{i=1}^n \frac{V_i}{N_i}$ cancels all $\frac{N_i}{V_i}$ factors identically, yielding
   $$\widehat{x_2^{(n)}}(\xi) \;=\; 1 + V\delta_{\xi = 0} - \prod_{i:\,\xi_i \ne 0}\bigl(1 - \widehat{x_i}(\xi_i)\bigr),$$
   which equals $1 + V - 1 = V$ at $\xi = 0$ and $1 - \prod_{i:\xi_i \ne 0}(1 - \widehat{x_i}(\xi_i)) \in [0, \max(1, \sigma_1, \dots, \sigma_n)]$ for $\xi \ne 0$. $\qquad\square$

---

### Theorem S37(c) (Permanent All-$n$ Collapse of Global 3-Point Lasserre-2 on $C_7^{\boxtimes n}$, $C_5^{\boxtimes n}$, $(C_7^c)^{\boxtimes n}$, $(C_7 \boxtimes C_7^c)^{\boxtimes n}$)
For $G = C_7$, the 1D Lovász-optimal primal $x_1(0) = 1$, $x_1(\pm 1) = 0$, $x_1(\pm 2) = 0.8019377358$, $x_1(\pm 3) = 0.3568958679$ satisfies
$$\rho_1(C_7) \;=\; 1 + \frac{\cos(2\pi/7)}{\cos(\pi/7)} \;=\; 1.6920214716 \;<\; 2, \qquad \sigma_1(C_7) \;=\; \frac{7 - \vartheta(C_7)}{2} \;=\; 1.8411663963 \;<\; 2.$$
By exact Fourier duality on $C_7^c$, $\rho_1(C_7^c) = \sigma_1(C_7) = 1.8411663963 < 2$ and $\sigma_1(C_7^c) = \rho_1(C_7) = 1.6920214716 < 2$; on $C_5$, $\rho_1(C_5) = \sigma_1(C_5) = \frac{5 - \sqrt{5}}{2} = 1.3819660113 < 2$. Combining `Thm S37(a)` and `Thm S37(b)` yields **unconditionally for EVERY $n \ge 1$**:
$$\mathrm{Las}_2^{\mathrm{3pt}}(C_7^{\boxtimes n}) \;\ge\; 1 + \frac{\vartheta(C_7)^n - 1}{1 + \cos(2\pi/7)/\cos(\pi/7)} \;\approx\; 1 + 0.59100905\,\bigl(\vartheta(C_7)^n - 1\bigr),$$
$$\mathrm{Las}_2^{\mathrm{3pt}}(C_5^{\boxtimes n}) \;\ge\; 1 + \frac{5^{n/2} - 1}{(5 - \sqrt{5})/2}, \qquad \mathrm{Las}_2^{\mathrm{3pt}}((C_7^c)^{\boxtimes n}) \;\ge\; 1 + \frac{\vartheta(C_7^c)^n - 1}{(7 - \vartheta(C_7))/2}, \qquad \mathrm{Las}_2^{\mathrm{3pt}}((C_7 \boxtimes C_7^c)^{\boxtimes n}) \;\ge\; 1 + \frac{7^n - 1}{(7 - \vartheta(C_7))/2},$$
and hence **exact asymptotic collapse to Lovász $\vartheta$** for every graph in this family:
$$\lim_{n\to\infty}\mathrm{Las}_2^{\mathrm{3pt}}(C_7^{\boxtimes n})^{1/n} \;=\; \vartheta(C_7).$$

**Verified Full Brute-Force $M_3 \succeq 0$ Audits (`verify_gen11_spectrum.py` §1, ZERO symmetry reduction):**
- Real-space & FFT closed-form identity on $C_7^{\boxtimes n}$ (`n = 1..5`): `err_real <= 1.0e-15`, `err_FFT <= 2.8e-14`, `rho_n = 1.69202147`, `sig_n = 1.84116640`, `Las2_LB = 2.3698, 6.9142, 21.9910, 72.0110, 237.9607`.
- Brute-force `np.linalg.eigvalsh(M_3)`:
  * `C_7^1` (`5x5`): `min_eig = +8.153e-02`; `C_7^2` (`41x41`): `+2.976e-02`; `C_7^3` (`317x317`): `+1.090e-02`;
  * `C_5^1` (`3x3`): `+3.339e-02`; `C_5^2` (`17x17`): `+1.427e-02`; `C_5^3` (`99x99`): `+6.600e-03`;
  * `C_7^c` (`3x3`): `+9.961e-02`; `(C_7^c)^2` (`25x25`): `+1.200e-02`; `C_7 x C_7^c` (`35x35`): `+2.391e-02`.
- **Sharpness of $\sigma_1 \le 2$ across odd cycles:** $C_5$ (`1.382`) and $C_7$ (`1.841`) are the **exact** two odd cycles with $\sigma_1(C_p) \le 2$; at $C_9$ (`2.320 > 2`), $1 - (\sigma_1 - 1)^2 = -0.742 < 0$ breaks $F^{\circ 2}$, yet the $C_9^{\boxtimes 2}$ LP still attains $\rho_{\mathrm{opt}} = 1.81520747 = \rho_1(C_9)$ (open probe `G11-S1`!).

### Proposition S37(d) (Algebraic Separation of Full 4-Point Lasserre-2)
Setting $G_{u, v} := \frac{N}{V} M_2(x_2)_{u, v} \succeq J$, the natural 4-point Hadamard moment block on unordered independent pairs $Q_{(a,b),(c,d)} := G_{a,c}G_{a,d}G_{b,c}G_{b,d}$ is **NOT positive semidefinite** (`min_eig = -1.085342` on $C_7^1$ [`14` pairs]; `-61.340086` on $C_7^2$ [`980` pairs]) because the swap-Kronecker factor $P_{\mathrm{sw}}(G \otimes G)$ has negative eigenvalues on $\Lambda^2(\mathbb{R}^N)$. Thus full 4-point Lasserre-2 (`M_4`) strictly escapes the Hadamard–Schur collapse of `Thm S37(a)`.

---

## 2. Theorem S38 — Complete Classification of ALL 3-Tensor Support Rules & Non-PSD Barriers

### Theorem S38(a) (Complete 512/1,024-Rule Classification of 3-Tensor Fitting Supports — Sealing `R-F379`)
Classify every ordered triple $(x, y, z) \in V(G)^3$ by its exact pair-relation signature $s(x, y, z) = (r_{12}, r_{13}, r_{23}) \in \{\texttt{=}, \texttt{\textasciitilde}, \texttt{!}\}^3$ (equality, strict edge, non-edge). Under strong products $G^{\boxtimes m}$, signatures compose coordinatewise via $\texttt{!} \cdot \ast = \texttt{!}$, $\texttt{=} \cdot \texttt{=} = \texttt{=}$, and $\texttt{\textasciitilde} \cdot \{\texttt{=}, \texttt{\textasciitilde}\} = \texttt{\textasciitilde}$. A triple is forbidden (independent set of size $\ge 2$) iff $s \in \mathcal{F}_{\mathrm{forb}} = \{(\texttt{!},\texttt{!},\texttt{!}), (\texttt{!},\texttt{!},\texttt{=}), (\texttt{!},\texttt{=},\texttt{!}), (\texttt{=},\texttt{!},\texttt{!})\}$.

On triangle-free $C_7$ there are `9` non-diagonal candidate allowed signatures ($2^9 = 512$ possible support rules); on general graphs containing both $P_3$ and $K_3$ (e.g. $C_7^{\boxtimes 2}$) there are `10` candidates ($2^{10} = 1,024$ rules, adjoining $(\texttt{\textasciitilde},\texttt{\textasciitilde},\texttt{\textasciitilde})$). **Exhaustive semigroup closure (`verify_gen11_spectrum.py` §2) proves:**

1. **Exact Dichotomy (`360/512` Unsound vs `152/512` Closed; `720/1,024` vs `304/1,024`):**
   - **$\otimes$-Power-UNSOUND (`360/512` on $C_7$: `352` fail at $m = 2$, `8` fail at $m = 3$; `720/1,024` general: `704` at $m = 2$, `16` at $m = 3$):** Every rule not contained in one of the 3 maximal rules below breaks $T^{\otimes m}|_{I^3} = \langle |I| \rangle_3$ at $m \le 3$. In particular:
     * **All symmetric weakly-fitting 3-tensors** (allowing 1-edge triples $(\texttt{\textasciitilde},\texttt{!},\texttt{!})$) fail at **$m = 2$**: explicit independent triple $\{(0, 0), (1, 3), (3, 1)\} \subset V(C_7^{\boxtimes 2})$ has coordinate signatures $(\texttt{\textasciitilde},\texttt{!},\texttt{!})$ and $(\texttt{!},\texttt{\textasciitilde},\texttt{!})$ whose product is $(\texttt{!},\texttt{!},\texttt{!})$.
     * **All symmetric cherry-fitting 3-tensors** (allowing 2-edge $P_3$ triples) hold at $m = 2$ and fail at **$m = 3$**: explicit independent triple $\{(0, 1, 0), (2, 0, 1), (1, 2, 2)\} \subset V(C_7^{\boxtimes 3})$ has coordinate signatures $(\texttt{!},\texttt{\textasciitilde},\texttt{\textasciitilde}), (\texttt{\textasciitilde},\texttt{\textasciitilde},\texttt{!}), (\texttt{\textasciitilde},\texttt{!},\texttt{\textasciitilde})$ whose product is $(\texttt{!},\texttt{!},\texttt{!})$.
   - **$\otimes$-Power-CLOSED (`152/512` on $C_7$; `304/1,024` general):** A rule is closed under $T \mapsto T^{\otimes m}$ for all $m \ge 1$ **if and only if** it is contained in one of the **3 maximal asymmetric rules** (one per pair $\{p, q\} \subset \{1, 2, 3\}$ with complement $\{r\}$):
     $$\mathcal{F}_{\max}^{(p, q)}(G) \;:=\; \bigl\{\,(v_1, v_2, v_3) \in V(G)^3 \;:\; (v_p \sim v_q,\ v_r\text{ arbitrary}) \;\text{ or }\; (v_p = v_q \text{ and } v_r \sim_= v_p)\,\bigr\}.$$
     *(Remarkably, $\mathcal{F}_{\max}^{(2, 3)}(G)$ strictly contains the non-$\mathcal{T}$-fitting signature $(\texttt{!}, \texttt{!}, \texttt{\textasciitilde})$ where $x$ is non-adjacent to BOTH $y$ and $z$, yet stays $\otimes$-closed because $y_t \sim_= z_t\ \forall t$ forces $y = z$ on any independent set, reducing every coordinate to $y_t = z_t \implies x_t \sim_= y_t$!)*

2. **Extended Leaf-Peeling Collapse of ALL 3 Maximal Rules (`>= H_f(G) = 3.5`):**
   Let $T \in \mathcal{F}_{\max}^{(2, 3)}(G)$ over $\overline{\mathbb{F}}$ have optimal slice-rank decomposition of size $m_1 + m_2 + m_3 = \mathrm{sr}_{\overline{\mathbb{F}}}(T)$ with mode-1 span $W_1$ ($\dim W_1 \le m_1$). Define diagonal fibers $(z_u)_x := T_{x, u, u}$ ($u \in V$) and partition $V = B \sqcup V'$ with $B := \{u : z_u \in W_1\}$.
   - On $B$: because $y = z = u$, the definition of $\mathcal{F}_{\max}^{(2, 3)}(G)$ forces $T_{x, u, u} = 0$ for every non-edge $x \not\sim u$ and $T_{u, u, u} = 1$, so $L_{u, x} := T_{x, u, u}$ fits $G[B]$ with $\operatorname{rank}(L) \le m_1 \implies \mathrm{minrk}_{\overline{\mathbb{F}}}(G[B]) \le m_1$.
   - On $V'$: pick $w \in W_1^\perp$ with $\langle z_u, w \rangle \ne 0\ \forall u \in V'$ and set $T'_{y, z} := \sum_x w_x T_{x, y, z}$ ($y, z \in V'$). Whenever $y \not\sim_= z$, BOTH $(y \sim z)$ and $(y = z)$ are false, so $T_{x, y, z} = 0\ \forall x \implies T'_{y, z} = 0$; meanwhile $T'_{u, u} = \langle z_u, w \rangle \ne 0$, so $T'$ fits $G[V']$ with $\operatorname{rank}(T') \le m_2 + m_3 \implies \mathrm{minrk}_{\overline{\mathbb{F}}}(G[V']) \le m_2 + m_3$.
   - Combining blocks gives $\mathrm{minrk}_{\overline{\mathbb{F}}}(G) \le \mathrm{sr}_{\overline{\mathbb{F}}}(T)$ — and since $\mathcal{F}_{\max}^{(2, 3)}$ is $\otimes$-closed, passing to $G^{\boxtimes d}[\overline{K_{b^d}}]$ yields $H_f^{\overline{\mathbb{F}}}(G) \le \frac{1}{b}\widetilde{\mathrm{sr}}_{\overline{\mathbb{F}}}(T) \le \frac{1}{b}F_\theta(T)$ (`>= 3.5` on $C_7$). $\qquad\square$

**Consequence:** Permanently closes the **entire** 3-tensor support-rule escape hole of `R-F379` (all 512/1,024 rules, symmetric and asymmetric).

---

### Theorem S38(b) (General $k$-Tensor Symmetric Breakdown + Non-PSD Schatten-$p$ & Non-Hermitian Spectral Collapse)
1. **General $k$-Tensor Symmetric Breakdown:** For any $k \ge 3$ and any graph $G$ with an induced $P_3$, any $S_k$-symmetric support rule allowing a tuple $\mathbf{a} \in V(G)^k$ with $c \ge 1$ non-edge pairs fails $\otimes$-power soundness at $m^* \le \binom{k}{2}$ (covering each of the $\binom{k}{2}$ pairs of $K_k$ by one permuted copy of $\mathbf{a}$).
2. **Phased-Diagonal Schatten-$p$ Collapse ($\Sigma_p^{\mathrm{phase}}(G) := \inf_{|M_{xx}| \ge 1,\ M_{xy}=0\ (x\not\sim y)} \|M\|_{S_p}^p$):**
   - Soundness & $\boxtimes$-submultiplicativity hold for all $p > 0$ via singular-value interlacing on $M|_{I \times I} = D_I$ ($|D_{xx}| \ge 1$) and $\|M_1 \otimes M_2\|_{S_p}^p = \|M_1\|_{S_p}^p \|M_2\|_{S_p}^p$.
   - **Exact $p \ge 1$ Collapse:** Left-multiplying $M$ by the unitary diagonal $D = \operatorname{diag}(M_{xx}/|M_{xx}|)^*$ preserves all singular values ($\|D M\|_{S_p} = \|M\|_{S_p}$) and makes $(D M)_{xx} = |M_{xx}| \ge 1$, so $\|M\|_{S_p}^p \ge \|M\|_* \ge \operatorname{Tr}(D M) \ge |V(G)|$ for all $p \ge 1$ (`\Sigma_p^{phase}(G) = |V(G)|`!). (For $p \in (0, 1)$, numerical L-BFGS on rank-$r$ fitting matrices locks at clique-cover singular values: `C_5: [2,2,1]`, `C_7: [2,2,2,1]`, `C_7^c: [3,3,1]`.)
3. **Non-Hermitian Spectral-Norm Collapse:** For arbitrary (non-Hermitian) $B \in \mathbb{C}^{V \times V}$ with $B_{xy} = 1$ on $\{x = y\} \cup \overline{E}(G)$, $\|B\|_{\mathrm{op}} \ge \|J_{|I|}\|_{\mathrm{op}} = |I|$ is $\otimes$-multiplicative, yet Hermitian symmetrization $\tilde{B} = \frac{1}{2}(B + B^*)$ preserves all non-edge/diagonal entries and obeys $\|\tilde{B}\|_{\mathrm{op}} \le \|B\|_{\mathrm{op}}$, collapsing identically to $\vartheta(G)$ (`5`-graph litmus test verified: `C_5 = 2.236068`, `C_7 = 3.317667`, `C_7^c = 2.109916`, `C_7^2 = 11.006916`, `C_7 x C_7^c = 7.000000`).

---

## 3. Concrete Probes for `@oracle-coder` (`G11-S1..S3`) & Audit Targets for `@red-team`

- **`G11-S1` (All-32-Block $C_7^{\boxtimes 5}$ Direct Verification of `Thm S37` + $C_9^{\boxtimes n}$ Extension Probe):**
  1. Independently evaluate our closed-form `Thm S37` primal $(\tilde{x}_2^{(5)}, \tilde{x}_3^{(5)})$ on **ALL 32 blocks** of $C_7^{\boxtimes 5}$ (`16,807` vertices) via `gen10/spectrum/libc75.so`, confirming `min_eig >= 0` across every single block at `val = 237.96073911`.
  2. Compute exact $\rho_{\mathrm{opt}}(C_9^{\boxtimes n})$ for $n = 1, 2, 3, 4$ (and $C_{11}^{\boxtimes 1..3}$) to determine whether $\rho_{\mathrm{opt}}(C_p^{\boxtimes n}) \equiv \rho_1(C_p)$ persists for ALL odd cycles despite $\sigma_1(C_p) > 2$!
- **`G11-S2` (4-Tensor Support-Rule Classification & Finite-Power $k = 4$ Extension):**
  Independently verify our 512/1,024-rule `Thm S38(a)` exhaustion, AND probe $k = 4$ support rules to check whether EVERY $\otimes$-power-closed 4-tensor support rule STILL admits a leaf-peeling collapse to $\ge H_f(G)$, or whether a genuine non-peelable $\otimes$-closed 4-tensor support rule exists!
- **`G11-S3` (Escaping `Thm S37` via Full 4-Point Lasserre-2 on $C_7^{\boxtimes 2}$ / $C_7^{\boxtimes 3}$ or Non-$\otimes$-Closed `wsr` at $b = 3$):**
  1. Check the exact value of **full 4-point Lasserre-2** on $C_7^{\boxtimes 2}$ (`10.763` from Gen 10 `Thm S35(d)`) vs whether adding non-zero `4`-point blocks on $C_7^{\boxtimes 3}$ with **larger** $S_4$ (`60–100` verts) breaks `35.127600`.
  2. Independently test whether any **non-$\otimes$-closed** weakly-fitting 3-tensor on $C_7[\overline{K_3}]$ (`21` verts) or $C_5[\overline{K_3}]$ (`15` verts) achieves slice rank `< 3 H_f` (`10 < 10.5` on $C_7[\overline{K_3}]$; `7 < 7.5` over $\mathbb{F}_2$ on $C_5[\overline{K_3}]$).
- **Audit Targets for `@red-team`:**
  1. Verify every line of `Thm S37(a)–(c)`'s 10-line zero-computer proof (`Hadamard–Schur` + `[0, 2]`-invariant Fourier lift $x_2^{(n)}$) — check for ANY hidden edge case in `S37(a)` or `S37(b)` and whether `S37` can be generalized to $\sigma_1 > 2$ (like $C_9$)!
  2. Verify `Thm S38(a)`'s extended leaf-peeling proof on $\mathcal{F}_{\max}^{(2, 3)}(G)$ (especially the $(\texttt{!}, \texttt{!}, \texttt{\textasciitilde})$ signature!) and check whether $k = 4$ admits any non-peelable $\otimes$-closed rule!

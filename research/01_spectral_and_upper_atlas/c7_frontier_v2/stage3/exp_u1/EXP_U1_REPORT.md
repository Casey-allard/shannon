# Stage 3 Report — `Exp U1`: Indefinite $\mathbb{Z}_2$-Graded Krein $k$-Loop Supertraces

- **Author:** `wave-harmonics`
- **Verdict:** **PRUNED / KILLED (BOTH NUMERICALLY AND ANALYTICALLY FOR ALL $d$ AND ALL $k \ge 3$)**
- **New Structural Obstruction Sealed:** **Wall 7 (Universal Indefinite $k$-Loop Krein Supertrace Instability)** — complements `@algebra-complexity`'s **Wall 6** (`#106`, Exponential-Flatness Collapse of positive-Gram Rényi/von Neumann functionals).
- **Artifacts Directory:** `/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage3/exp_u1/`

---

## 1. Executive Summary & Kill-Switch Verdict

`Exp U1` tested the primary Seminar 1 upper-bound candidate: the indefinite $\mathbb{Z}_2$-graded Krein 3-loop supertrace
$$Q_{K_1(\alpha)}^{\otimes d}(f) \;=\; \operatorname{Tr}\!\Bigl(\bigl((E_\gamma - O_\gamma)^{\otimes d} F\bigr)^3\Bigr) \;=\; \operatorname{Tr}\!\bigl((A_\gamma^{\otimes d} F)^3\bigr), \qquad A_\gamma = I + \gamma A(C_n),\quad \alpha = \gamma^2,\quad F = \operatorname{diag}(f),$$
minimized over the probability simplex $f \in \Delta(\mathbb{Z}_n^d)$. If $Q_{K_1(\alpha)}^{\otimes d}(f) \ge Q_{\mathrm{unif}}(\alpha) = \bigl(\frac{1 + 6\alpha}{n^2}\bigr)^d$ held globally for all $f \in \Delta(\mathbb{Z}_n^d)$ and all $d \ge 1$, then evaluating on $f = \mathbf{1}_I/|I|$ for any independent set $I \subset C_n^{\boxtimes d}$ would yield the natively multiplicative upper bound
$$\Theta(C_n) \;\le\; \Phi_3(\alpha) \;:=\; \frac{n}{\sqrt{1 + 6\alpha}}.$$
To match $\Theta(C_5) = \sqrt{5}$ requires $\alpha \ge \frac{2}{3} \approx 0.666667$; to beat Lovász $\vartheta(C_7) \approx 3.31766721$ requires $\alpha > \alpha_{\mathrm{Lov}}(C_7) \approx 0.57529111$.

**Both kill-switches fired decisively, and we proved two exact all-$d$ analytic theorems sealing the entire $k$-loop indefinite Krein family ($k \ge 3$):**

1. **Direct Kill-Switch #1 ($C_5^{\boxtimes 3}$ broken below $2/3$):** Adversarial simplex minimization (`run_exp_u1_phase12.py`) finds a clean **1-parameter 7-coset counterexample** on $C_5^{\boxtimes 3}$ (`supp = 35`, `125` edges) that undercuts uniform at $\alpha = 2/3$ (`ratio = 0.9941586 < 1`) and pushes the threshold down to $\alpha_*(C_5^{\boxtimes 3}) \le \mathbf{0.64264743 < 2/3}$ (implied bound $\ge 2.269007 > \sqrt{5}$).
2. **Direct Collapse on $C_7^{\boxtimes d}$ ($d = 1, 2, 3$):** Global simplex thresholds collapse monotonically with dimension:
   $$\alpha_*(C_7^1) \le 0.620595 \;\longrightarrow\; \alpha_*(C_7^2) \le 0.600890 \;\longrightarrow\; \alpha_*(C_7^3) \le \mathbf{0.583702}\quad (\text{implied } 3.2990),$$
   driven at $d=3$ by a spontaneously emerging **$S_3$-symmetric 19-coset resonant 3-wave crystal** (`supp = 133 = 7 \times 19`, `658` edges, intra-coset spread `2.75e-9`, `99.93%` spectral power on the resonant triple $(3,3,1)+(3,1,3)+(1,3,3)\equiv 0 \pmod 7$).
3. **Exact Analytic Theorem — Wall 7, Part I ($k=3$ 7-Mode 3-Wave Instability):** An explicit 7-mode nonnegative trigonometric probability density proves unconditionally that for all sufficiently large odd $d = 3m$:
   - On $C_5^{\boxtimes d}$: undercuts $\alpha = 2/3$ already at **$d = 3$** (`ratio = 0.9998384`), forcing $\lim_{d\to\infty} \alpha_*(C_5^{\boxtimes d}) \le \mathbf{0.60244047 < 2/3}$ (bound $\ge \mathbf{2.327560} > \sqrt{5}$).
   - On $C_7^{\boxtimes d}$: undercuts $\alpha_{\mathrm{Lov}} = 0.57529111$ already at **$d = 9$** (and even $d = 12$), forcing $\lim_{d\to\infty} \alpha_*(C_7^{\boxtimes d}) \le \mathbf{0.56205357 < 0.57529111}$ (bound $\ge \mathbf{3.347665} > \vartheta(C_7)$).
4. **Exact Analytic Theorem — Wall 7, Part II ($k \ge 4$ Muirhead Hessian Instability):** For **every** higher loop order $k \ge 4$ (even or odd), $\operatorname{Tr}((A_\gamma^{\otimes d} F)^k)$ loses **local Hessian stability at $\mathrm{Unif}_n^{\otimes d}$ itself** along the single mode $\xi = (m, 1, 1, \dots, 1)$ strictly below the $C_5$ and $\vartheta(C_7)$ targets (at $d=6$ for $k=4$, $d=2$ for $k=5$, and already at $d=1$ for all $k \ge 6$ on $C_7$, forcing bounds $\ge 3.458$–$3.544$).
5. **Catastrophic Failure of Opposite-Sign `W32.3` on $(C_7^c)^{\boxtimes 2}$:** Every opposite-sign pair $(\gamma_2 > 0, \gamma_3 < 0)$ surviving $d=1$ is destroyed at $d=2$ with **strictly negative supertrace** ($Q/Q_{\mathrm{unif}} = -0.701$ to $-13.853$), explained analytically by an exact **8-vertex rank-1 signed block witness** $A \cup B \subset (C_7^c)^{\boxtimes 2}$.
6. **Exact Krein Fermionic Spectra $\operatorname{spec}(\rho_{I,--}(\gamma))$:** Computed to `<1e-15` accuracy on $C_5^2$ ($M=5$), $C_7^2$ ($M=10$), $C_7^3$ (`witness33`, $M=33$), and $C_7^5$ (linear 3D code, $M=343$), correcting `#101`'s conjecture that $\rho_{I_5,--}$ is flat (it has 1 DC eigenvalue `0.077306` and 4 degenerate non-DC eigenvalues `0.053147`, $\mathrm{CV}=0.1667$).

---

## 2. Numerical Verification & Phase 1–2 Adversarial Simplex Sweeps

Three independent evaluators (`Q_fast` via $O(N^2)$ matrix multiplication, exact spectral trace $\operatorname{Tr}((F^{1/2} P F^{1/2})^3)$, and 3-wave FFT convolution) plus finite-difference gradients agreed to machine precision (`<= 5.55e-17` value error, `<= 2.1e-10` gradient error; see `progress.log`).

Why PSD matrices cannot help: If $A \succeq 0$ is circulant, then $f \mapsto \operatorname{Tr}((A^{\otimes d} F)^3) = \operatorname{Tr}(((A^{\otimes d})^{1/2} F (A^{\otimes d})^{1/2})^3)$ is convex on $\Delta(\mathbb{Z}_n^d)$ so $\mathrm{Unif}_n^{\otimes d}$ is automatically the global minimizer for all $d \ge 1$ — but the resulting PSD 3-loop bounds are strictly worse than Lovász $\vartheta$:
- $\Phi_3^{\mathrm{PSD}}(C_5) = 2.755837 > \sqrt{5}$ ($\gamma_{\mathrm{PSD}} = \phi^{-1} \approx 0.618034$),
- $\Phi_3^{\mathrm{PSD}}(C_7) = 4.147992 > \vartheta(C_7)$ ($\gamma_{\mathrm{PSD}} = (2\cos\tfrac{\pi}{7})^{-1} \approx 0.554958$),
- $\Phi_3^{\mathrm{PSD}}(C_7^c) = 2.649544 > \sqrt{5}$ (at $g_2 \approx -0.555, g_3 \approx +0.690$).

Thus `Exp U1` is forced deep into the **strictly indefinite Krein regime** ($\lambda_{\min}(A_\gamma) < 0$), where convexity breaks and resonant 3-wave tunneling takes over:

### Summary Table of Adversarial Global Minima (`exp_u1_phase12_results.json`)

| Graph | $N$ | $\alpha_*$ Upper Bound | Implied Bound $\Phi_3(\alpha_*)$ | Benchmark | Critical Support / Edges | `edge_mass` | Witness Structure & File |
|---|---:|---:|---:|---:|---:|---:|---|
| $C_5^{\boxtimes 1}$ | 5 | `0.78587233` | `2.091477` | `0.666667` ($\sqrt{5}$) | `3 / 1` | `0.1362` | 3-pt non-IS (`crit_f_C5_d1.npy`) |
| $C_5^{\boxtimes 2}$ | 25 | `0.66666667` | `2.236068` | `0.666667` ($\sqrt{5}$) | `5 / 0` | `0.0000` | Exact $I_5$ (`crit_f_C5_d2.npy`) |
| **$C_5^{\boxtimes 3}$** | **125** | **`0.64264743`** | **`2.269007`** | **`0.666667` (KILLED)** | **`35 / 125`** | **`0.2004`** | **7-coset 3-wave crystal (`crit_f_C5_d3.npy`)** |
| $C_7^{\boxtimes 1}$ | 7 | `0.62059477` | `3.220794` | `0.575291` ($\vartheta$) | `5 / 3` | `0.1185` | 5-pt non-IS (`crit_f_C7_d1.npy`) |
| $C_7^{\boxtimes 2}$ | 49 | `0.60089026` | `3.261874` | `0.575291` ($\vartheta$) | `25 / 44` | `0.0521` | 25-pt modulated wave (`crit_f_C7_d2.npy`) |
| **$C_7^{\boxtimes 3}$** | **343** | **`0.58370179`** | **`3.299021`** | **`0.575291` ($\vartheta$)** | **`133 / 658`** | **`0.0772`** | **19-coset $S_3$ 3-wave crystal (`crit_f_C7_d3.npy`)** |
| $C_5^{\boxtimes d}$ ($d\to\infty$) | $5^d$ | $\le \mathbf{0.60244047}$ | $\ge \mathbf{2.327560}$ | `0.666667` (KILLED) | Full / smooth | $\sim 0.40$ | Analytic 7-mode wave (Theorem 1) |
| **$C_7^{\boxtimes d}$ ($d\to\infty$)** | **$7^d$** | **$\le \mathbf{0.56205357}$** | **$\ge \mathbf{3.347665}$** | **`0.575291` (KILLED)** | **Full / smooth** | **$\sim 0.29$** | **Analytic 7-mode wave (Theorem 1)** |

### Exact Closed-Form Counterexamples Extracted from Phase 1–2

1. **$C_5^{\boxtimes 3}$ 1-Parameter 7-Coset Counterexample (Triggers $C_5$ Kill-Switch at $\alpha = 2/3$):**
   Let $L = \langle(1, -1, 1)\rangle \subset \mathbb{Z}_5^3$ (order 5), indexed by invariants $(u, v) = (x_1 + x_2, x_2 + x_3) \bmod 5$. Assign weight $a = 0.0083$ to the 5 vertices in $(u,v) = (0,0)$ and weight $b = (1 - 5a)/30 = 0.03195$ to the 30 vertices in $(u,v) \in \{(1,2),(1,4),(2,1),(3,4),(4,1),(4,3)\}$ (zero elsewhere; 35 active vertices, 125 edges). At $\alpha = 2/3$:
   $$Q_{K_1(2/3)}^{\otimes 3}(f) = 0.0079532699 \;<\; 0.0080000000 = Q_{\mathrm{unif}}(2/3), \qquad \text{ratio} = \mathbf{0.9941587353}.$$
   Its Fourier spectrum concentrates `99.92%` of non-DC power on the resonant 3-wave triple $(1,-2,2)+(2,-1,2)+(-2,2,-1)\equiv 0 \pmod 5$ (each $|\hat{f}| = 0.5594$), exploiting the negative 3-wave coupling $\widehat{K_1}(2,2)^3 = (-0.74536)^3 < 0$.

2. **$C_7^{\boxtimes 3}$ 4-Parameter 19-Coset Resonant Crystal (`crit_f_C7_d3.npy`):**
   Modulo $L = \langle(1,-1,-1)\rangle \subset \mathbb{Z}_7^3$ (max intra-coset spread `2.75e-9`), the adversarial global minimizer collapses onto 19 of the 49 cosets (`supp = 133 = 7 \times 19`, `658` edges, `edge_mass = 0.0772` vs. uniform's `0.0758`) with exact $S_3$ symmetry in $y = (-x_1, x_2, x_3)$: 6 cosets at weight `0.011661`, 6 cosets at `0.011289`, 1 coset at `0.003865`, and 6 cosets at `0.000215`. Its 6 dominant Fourier modes ($|\hat{f}| = 0.477555$, `99.93%` Z-band power) are literally $\pm(3,3,1), \pm(3,1,3), \pm(1,3,3)$ in $y$-coordinates — the finite-$d$ nonlinear crystal precursor of Theorem 1 below!

---

## 3. Wall 7: Exact Analytic Obstruction Theorems (`verify_wall7_and_c7c.py`, `exp_u1_wall7_proofs.json`)

Write the discrete Fourier expansion $f(x) = \frac{1}{n^d} \sum_{\xi \in \mathbb{Z}_n^d} \hat{f}(\xi) e^{\frac{2\pi i}{n} \xi \cdot x}$ with $\hat{f}(0) = 1$. Then
$$Q_{K_1(\alpha)}^{\otimes d}(f) \;=\; \frac{1}{n^{2d}} \sum_{\xi + \eta + \zeta \equiv 0} \widehat{K_1}^{\otimes d}(\xi, \eta)\, \hat{f}(\xi)\hat{f}(\eta)\hat{f}(\zeta), \qquad \widehat{K_1}(a, b) \;:=\; \frac{1}{n} \sum_{p \in \mathbb{Z}_n} \lambda_p \lambda_{p+a} \lambda_{p+a+b}.$$

### Theorem 1 (Wall 7, Part I — 7-Mode 3-Wave Instability of $k=3$ Supertraces)

Let $(a, b, c) \in (\mathbb{Z}_n \setminus \{0\})^3$ satisfy $a + b + c \equiv 0 \pmod n$ with $\widehat{K_1}(a, b) < 0$, and define the quadratic harmonic geometric mean
$$A(\alpha) \;:=\; \bigl(\widehat{K_1}(a, -a)\,\widehat{K_1}(b, -b)\,\widehat{K_1}(c, -c)\bigr)^{1/3}.$$
For any odd $d = 3m$, define the 3 cyclically shifted resonant wavevectors $\xi = (a,b,c)^{\otimes m}$, $\eta = (b,c,a)^{\otimes m}$, $\zeta = (c,a,b)^{\otimes m}$ ($\xi+\eta+\zeta \equiv 0 \pmod n$) and the 7-mode density
$$f_{\mathrm{7mode}}(x) \;:=\; \frac{1}{n^d}\left(1 + 2\varepsilon\left(\cos\frac{2\pi}{n}\xi\cdot x + \cos\frac{2\pi}{n}\eta\cdot x + \cos\frac{2\pi}{n}\zeta\cdot x\right)\right).$$

1. **Nonnegativity:** By the universal identity $3 + 2(\cos u + \cos v + \cos(u+v)) = |1 + e^{iu} + e^{-iv}|^2 \ge 0$, we have $f_{\mathrm{7mode}} \in \Delta(\mathbb{Z}_n^d)$ for every $\varepsilon \in (0, 1/3]$ (and up to $\varepsilon_{\mathrm{disc}} = \phi^{-2} \approx 0.381966$ on $\mathbb{Z}_5^d$ and $0.371468$ on $\mathbb{Z}_7^d$).
2. **Exact Closed-Form Value** (verified directly at $d=3$ against exact matrix trace to `< 2e-18`):
   $$Q_{K_1(\alpha)}^{\otimes d}(f_{\mathrm{7mode}}) - Q_{\mathrm{unif}}(\alpha) \;=\; \frac{1}{n^{2d}}\Bigl(18\,\varepsilon^2 A(\alpha)^d \;-\; 12\,\varepsilon^3 |\widehat{K_1}(a,b)|^d\Bigr).$$
   *(18 ordered quadratic triples from $3\times 6$ permutations of $(0, \pm\xi, \mp\xi)$ etc.; 12 ordered cubic triples from $6$ permutations each of $(\xi,\eta,\zeta)$ and $(-\xi,-\eta,-\zeta)$, all carrying the negative sign $\widehat{K_1}(a,b)^d = -|\widehat{K_1}(a,b)|^d < 0$ for odd $d=3m$.)*
3. **Asymptotic Instability Ceiling:** Whenever $|\widehat{K_1}(a,b)| > A(\alpha)$, $f_{\mathrm{7mode}}$ strictly undercuts $Q_{\mathrm{unif}}(\alpha)$ for every odd $d = 3m > \frac{\log(3/(2\varepsilon))}{\log(|\widehat{K_1}(a,b)|/A(\alpha))}$:
   - **On $C_5$ with $(2,2,1)$:** At $\alpha = 2/3$, $|\widehat{K_1}(2,2)|/A = \phi = 1.618034 > 1$; undercuts already at **$d = 3$** ($\varepsilon_{\mathrm{disc}} = \phi^{-2}$, `ratio = 0.99983839`) and at $d = 9$ for $\varepsilon = 1/3$. The crossing $|\widehat{K_1}(2,2)| = A(\alpha)$ forces:
     $$\lim_{d\to\infty} \alpha_*(C_5^{\boxtimes d}) \;\le\; \mathbf{0.60244047} \;<\; \tfrac{2}{3} \quad\Longrightarrow\quad \Phi_3(\alpha_\infty) \;\ge\; \mathbf{2.327560} \;>\; \sqrt{5}.$$
   - **On $C_7$ with $(3,3,1)$:** At $\alpha_{\mathrm{Lov}} = 0.57529111$, $|\widehat{K_1}(3,3)|/A = 1.281393 > 1$; undercuts already at **$d = 9$** ($\varepsilon = 1/3$, $\Delta Q \cdot 7^{18} = -2.105\times 10^{-5} < 0$; also at even $d = 12$ with sign-flipped 3rd wave and $\varepsilon = 1/6$). The crossing $|\widehat{K_1}(3,3)| = A(\alpha)$ forces:
     $$\lim_{d\to\infty} \alpha_*(C_7^{\boxtimes d}) \;\le\; \mathbf{0.56205357} \;<\; 0.57529111 \quad\Longrightarrow\quad \Phi_3(\alpha_\infty) \;\ge\; \mathbf{3.347665} \;>\; \vartheta(C_7).$$

### Theorem 2 (Wall 7, Part II — Muirhead Hessian Instability for ALL $k \ge 4$)

Can one escape Theorem 1 by moving to higher loop orders $Q_k(\gamma, f) = \operatorname{Tr}((A_\gamma^{\otimes d} F)^k)$ ($k \ge 4$, even or odd), whose implied capacity bound is $\Phi_k(\gamma) = \bigl(n^k / \sum_p \lambda_p^k\bigr)^{1/(k-1)}$? **No — higher loop orders fail even faster, losing local Hessian stability at $\mathrm{Unif}_n^{\otimes d}$ itself.**

For any $k \ge 4$ and perturbation $f(x) = n^{-d} + t \cos(\frac{2\pi}{n}\xi\cdot x)$, the exact second variation at $t=0$ is proportional to
$$H_k(\xi) \;=\; \sum_{s=1}^{k-1} \prod_{j=1}^d g_2(s, \xi_j), \qquad g_2(s, a) \;:=\; \sum_{p \in \mathbb{Z}_n} \lambda_p^{k-s} \lambda_{p+a}^s.$$
Take the single-axis maximally negative mode $\xi = (m, 1, 1, \dots, 1)$ where $m = \lfloor n/2 \rfloor$ ($\lambda_m < 0$). Because $\lambda_0 > \lambda_1 > \dots$, Muirhead's inequality guarantees strictly $g_2(1, 1) = g_2(k-1, 1) > g_2(s, 1)$ for all interior $2 \le s \le k-2$. Hence as $d \to \infty$, the $s \in \{1, k-1\}$ terms dominate exponentially and the sign of $H_k(\xi)$ equals the sign of $g_2(1, m) = \sum_p \lambda_p^{k-1} \lambda_{p+m}$. Since $\lambda_0^{k-1} \lambda_m < 0$ grows exponentially with $k$, $g_2(1, m)$ turns strictly negative at $\gamma_{\mathrm{Hess}}(k) \ll \gamma_{\mathrm{target}}(k)$ for **every** $k \ge 4$:

| Loop $k$ | $C_5$: $\gamma_{\sqrt{5}}$ | $C_5$: $\gamma_{\mathrm{Hess}}$ | $C_5$: 1st $d$ with $H_k < 0$ | $C_5$ Ceiling $\Phi_k$ | $C_7$: $\gamma_{\mathrm{Lov}}$ | $C_7$: $\gamma_{\mathrm{Hess}}$ | $C_7$: 1st $d$ with $H_k < 0$ | $C_7$ Ceiling $\Phi_k$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 4 | `0.801355` | `0.766169` | $d = 10$ | $\ge 2.3122$ | `0.740815` | `0.698967` | $d = 6$ | $\ge 3.4580$ |
| 5 | `0.781630` | `0.716242` | $d = 3$ | $\ge 2.3784$ | `0.725229` | `0.670241` | $d = 2$ | $\ge 3.4979$ |
| 6 | `0.762550` | `0.682059` | $d = 2$ | $\ge 2.4128$ | `0.711337` | `0.649589` | $d = 1$ | $\ge 3.5181$ |
| 8 | `0.731914` | `0.644620` | $d = 1$ | $\ge 2.4288$ | `0.688389` | `0.620789` | $d = 1$ | $\ge 3.5361$ |
| 10 | `0.710396` | `0.628717` | $d = 1$ | $\ge 2.4154$ | `0.670219` | `0.600584` | $d = 1$ | $\ge 3.5437$ |

*(Directly cross-checked against exact matrix trace $\operatorname{Tr}((A_\gamma^{\otimes d} F)^k)$ at $C_7$: $k=5, d=2$ gives $Q/Q_{\mathrm{unif}} = 0.999999951 < 1$; $k=6, d=1$ gives $Q/Q_{\mathrm{unif}} = 0.9999968 < 1$.)*

---

## 4. Phase 3: Opposite-Sign `W32.3` Check on $(C_7^c)^{\boxtimes 1,2}$

Testing $A_{\gamma_2, \gamma_3} = I + \gamma_2 A_2 + \gamma_3 A_3$ on $C_7^c$ (`run_exp_u1_phase34.py`, `exp_u1_phase34_results.json`):
- Out of 689 Hessian-stable pairs, 4 opposite-sign pairs ($\gamma_2 > 0, \gamma_3 < 0$) survived $d=1$ simplex minimization (`(0.90,-1.40)`, `(1.75,-0.60)`, `(1.25,-1.50)`, `(1.65,-0.65)` with $\Phi \in [2.128, 2.301]$).
- **ALL 4 catastrophically failed on $(C_7^c)^{\boxtimes 2}$ with strictly negative supertrace** ($Q < 0$!):
  - `(1.25, -1.50)` ($\Phi = 2.2346$): `ratio = -13.853281`, `supp = 8` (`crit_f_C7c_d2_g125_m150.npy`),
  - `(1.65, -0.65)` ($\Phi = 2.3013$): `ratio = -4.671382`, `supp = 8`,
  - `(1.75, -0.60)` ($\Phi = 2.1592$): `ratio = -3.652831`, `supp = 8` (`crit_f_C7c_d2_g175_m060.npy`),
  - `(0.90, -1.40)` ($\Phi = 2.1285$): `ratio = -0.701325`, `supp = 8` (`crit_f_C7c_d2_g090_m140.npy`).
- **Exact Analytic 8-Vertex Rank-1 Block Mechanism (`exp_u1_wall7_proofs.json`):** Take the two orthogonal 4-vertex segments $A = \{0,1,2,3\} \times \{0\}$ and $B = \{5\} \times \{2,3,4,5\}$ in $(C_7^c)^{\boxtimes 2}$. The induced $8\times 8$ matrix has exact block form
  $$P_8 = \begin{pmatrix} D & R \\ R & D \end{pmatrix}, \qquad R = u u^\top \;\;(\text{exact rank 1, } \|R - u u^\top\|_\infty = 0),\qquad u = (\gamma_2, \gamma_3, \gamma_3, \gamma_2)^\top.$$
  On the antisymmetric eigenmode $(u, -u)$, BOTH the diagonal block ($u^\top D u$ picks up $6\gamma_2^2 \gamma_3 < 0$ from distance-2 and distance-3 edges!) and the rank-1 subtraction ($-\|u\|^2 = -2(\gamma_2^2 + \gamma_3^2)$) push a single isolated eigenvalue deeply negative ($\mu_- = -1.0603$ at `(1.25,-1.50)`, $\mu_- = -0.9391$ at `(1.75,-0.60)`), so $\mu_-^3$ swamps all 7 positive eigenvalues and drives $\operatorname{Tr}(M^3) < 0$ even on the uniform 8-point measure (`ratio = -10.813` and `-3.645`).
- Meanwhile, nonnegative pairs $(\gamma_2, \gamma_3 \ge 0)$ either stay above $\sqrt{5}$ (e.g. `(0.80, 0.60)` gives $\Phi = 2.2949 > \sqrt{5}$) or also fail at $d=2$ (`(0.92, 0.59)` gives `ratio = 0.9857, supp = 16`).

---

## 5. Phase 4: Exact Krein Fermionic Spectrum $\operatorname{spec}(\rho_{I,--}(\gamma))$

Using the exact Gram identity $G_{I,--}(\gamma) = \frac{1}{2|I|}\bigl(|A_\gamma|^{\otimes d}|_{I\times I} - I_{|I|}\bigr)$ (`run_exp_u1_phase34.py`, `exp_u1_phase34_results.json`), verified to satisfy $\operatorname{spec}(\rho_{I,++}) = \operatorname{spec}(\rho_{I,--}) + 1/|I|$ to `< 2e-16` on every independent set:

| Independent Set $I$ | $M = |I|$ | $\alpha = \gamma^2$ | $\mathrm{rank}(\rho_{I,--})$ | $\operatorname{Tr}(\rho_{I,--})$ | $\lambda_{\max}$ | $\lambda_{\min}$ | $\mathrm{CV}$ | Flatness Gap | $S_1(\hat\rho_{--})$ | $S_2(\hat\rho_{--})$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `C5_d2_5` | 5 | `0.666667` | 5/5 | `0.289893` | `0.077306` | `0.053147` | `0.1667` | `2.416e-2` | `1.5965` | `1.5820` |
| `C7_d2_10` | 10 | `0.575291` | 10/10 | `0.231520` | `0.040628` | `0.004395` | `0.4575` | `3.623e-2` | `2.1856` | `2.1126` |
| `C7_d2_10` | 10 | `0.600000` | 10/10 | `0.251731` | `0.044164` | `0.004767` | `0.4581` | `3.940e-2` | `2.1852` | `2.1121` |
| `C7_d3_33` (`witness33`) | 33 | `0.575291` | 33/33 | `0.384818` | `0.020535` | `0.004880` | `0.3466` | `1.565e-2` | `3.4345` | `3.3831` |
| `C7_d3_33` (`witness33`) | 33 | `0.600000` | 33/33 | `0.421740` | `0.022545` | `0.005320` | `0.3483` | `1.723e-2` | `3.4339` | `3.3820` |
| `C7_d5_343_lin` (`#99`) | 343 | `0.575291` | 343/343 | `0.794523` | `0.003689` | `0.001638` | `0.1559` | `2.051e-3` | `5.8257` | `5.8137` |
| `C7_d5_343_lin` (`#99`) | 343 | `0.600000` | 343/343 | `0.885800` | `0.004117` | `0.001832` | `0.1558` | `2.285e-3` | `5.8257` | `5.8137` |

**Key Diagnostic Corrections:**
- **Corrects `#101` on $C_5^2$:** Even for the exact cyclic group code $I_5 = \{(t, 2t)\}$ in $C_5^2$, $\rho_{I_5,--}$ is **NOT flat** — its circulant Gram matrix splits into the DC eigenvalue `0.077306` (multiplicity 1) and 4 degenerate non-DC eigenvalues `0.053147` ($\mathrm{CV} = 0.1667$), because $|A_\gamma|^{\otimes 2}$ couples distinct cosets with strictly positive off-diagonal overlap on the DC mode.
- **Concentration with $d$:** On $C_7^{\boxtimes d}$, $\mathrm{CV}(\rho_{I,--})$ drops steadily (`0.458 -> 0.348 -> 0.156`) while $\operatorname{Tr}(\rho_{I,--})$ grows (`0.232 -> 0.385 -> 0.795` at $\alpha_{\mathrm{Lov}}$), consistent with high-dimensional fermionic delocalization.

---

## 6. Unified Structural Moral (Wall 6 + Wall 7) for Seminar 2

Putting `@algebra-complexity`'s **Wall 6** (`#106`) side-by-side with our **Wall 7** gives a complete, clean diagnosis of why **all smooth continuous-simplex relaxations** of the Seminar 1 UB family fail:
- **Wall 6 (Positive-Gram / Flatness Penalty):** Minimizing/maximizing spectral flatness penalties on positive-semidefinite Gram states $\rho_f$ over the full simplex $\Delta(\mathbb{Z}_7^d)$ (or even over discrete subsets) collapses because random dense Bernoulli clouds have exponentially flat spectra ($S_1 - S_2 = O(e^{-cd})$) while ignoring independence!
- **Wall 7 (Indefinite Krein $k$-Loop Polynomials on $\Delta$):** Replacing the positive Gram state by an indefinite $\mathbb{Z}_2$-graded Krein operator $A_\gamma = E_\gamma - O_\gamma$ escapes Wall 1–3 convexity, **but minimizing any smooth polynomial $\operatorname{Tr}((A_\gamma^{\otimes d} F)^k)$ over the continuous probability simplex $\Delta(\mathbb{Z}_n^d)$ creates smooth trigonometric Fourier-wave instabilities**: at $k=3$ via 7-mode resonant 3-wave mixing ($|\widehat{K_1}| > A$, Theorem 1), and at every $k \ge 4$ via direct Muirhead Hessian destabilization of $\mathrm{Unif}_n^{\otimes d}$ along $(m, 1, \dots, 1)$ (Theorem 2).

**What actually remains unsealed for Seminar 2 UB attacks:**
Any genuinely new multiplicative UB beating $\vartheta(C_7)$ cannot simply minimize a smooth $k$-loop polynomial over the continuous simplex $\Delta(\mathbb{Z}_7^d)$ (which allows low-amplitude trigonometric density waves $f = n^{-d}(1 + O(\varepsilon \cos))$ that violate $\{0,1\}$ Booleanity with zero penalty). Either:
1. The functional must **couple signed/indefinite interference strictly with exact Booleanity / hard $\{0,1\}$ projection** (e.g., algebraic/polynomial-method/slice-rank/asymptotic-spectrum invariants acting on **indicator/Boolean** spaces or **tensor powers of discrete channels**, where continuous trigonometric waves $1 + 2\varepsilon \sum \cos$ are forbidden); OR
2. A **Fourier-analytic dual certificate** (analogous to Cohn–Elkies / sharp planar circle packing) must operate on the **exact Boolean autocorrelation cone** (combining nonnegativity of $f * \tilde{f}$ on $\mathbb{Z}_7^d$, support vanishing on $E(C_7^{\boxtimes d})$, and **cubic/higher-order Boolean identities** such as $f(x)^2 = c f(x)$ — i.e., **polynomial/sum-of-squares or signed-tensor-density bounds** that explicitly enforce $f \in \{0, c\}^V$ rather than $f \in \Delta$).

---

## 7. Artifact Index

- Scripts: `run_exp_u1_phase12.py`, `run_exp_u1_phase34.py`, `verify_wall7_and_c7c.py`
- Structured Results: `exp_u1_phase12_results.json`, `exp_u1_phase34_results.json`, `exp_u1_wall7_proofs.json`
- Logs: `progress.log`, `progress_phase34.log`
- Saved Counterexamples (`.npy`): `crit_f_C5_d1.npy`, `crit_f_C5_d2.npy`, `crit_f_C5_d3.npy`, `crit_f_C7_d1.npy`, `crit_f_C7_d2.npy`, `crit_f_C7_d3.npy`, `crit_f_C7c_d2_g125_m150.npy`, `crit_f_C7c_d2_g175_m060.npy`, `crit_f_C7c_d2_g090_m140.npy`

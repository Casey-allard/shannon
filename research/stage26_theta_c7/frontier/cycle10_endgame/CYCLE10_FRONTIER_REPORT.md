# Stage 26 Cycle 10 Endgame — Frontier Report (`frontier-inventor`, Option 10-C)

**North-Star Target Corridor (Pure-Kernel Lean 4 Certified, `ShannonC7/Main.lean`, read-only):**
$$3.258840066218353 \;\le\; \Theta(C_7) \;\le\; \vartheta(C_7) \;=\; \frac{7\cos(\pi/7)}{1 + \cos(\pi/7)} \;\approx\; 3.3176672073940954 \;<\; 3.317667207395$$
*(External uncertified lower checkpoint: `3.2588407507589744... < Theta(C_7) <= vartheta(C_7)`.)*

**Deliverables (`frontier/cycle10_endgame/`):**
- Master 50-digit `mpmath.iv(50)` certifier (including 50-digit primal-feasibility verification of all $7^2 = 49$ and $7^3 = 343$ DFT eigenvalues of explicit non-separable PSD kernels): `cycle10_frontier_cert.py` $\to$ `cycle10_frontier_cert_out.json` (`ALL_PASS=True`, `-B -W error`).
- Independent zero-shared-code verifier (`scipy.optimize.linprog`, direct `fftn` witness audit for $k=2,3$, 60-digit arithmetic, generator-matrix & syndrome-space spatial counts, skew-line `S_27` construction): `verify_cycle10_frontier.py` (`3/3 ALL_PASS`, `-B -W error`).

---

## Executive Summary — Six Certified Cycle 10 Endgame Theorems

| Theorem | Track | Core Certified Statement (`mpmath.iv(50)` + Exact Proofs) |
| :--- | :---: | :--- |
| **`Thm F10-Galois-Act`** | B1 | **Unrestricted Nonlinear Block Exact-$D_{\mathrm{act}}$ PSD Variance Collapse ($k = 1, 2, 3$):** By Cycle 9 `Thm F9-Qw`(3), any rate $R = \vartheta(C_7)e^{-\varepsilon} < \Theta(C_7)$ admits a $w$-quiet unrestricted nonlinear code with $\sum_{\xi \neq 0} P_{C_n}(\xi)\psi_w(\xi) \le D_{\mathrm{act}}(\varepsilon) := (1+\eta^n)e^{\varepsilon n} - 1$ for ANY $w \in \mathcal{P}_k = \{w \ge 0 : w(0)=1, \max_{x \neq 0} w(x) < 1, \widehat{w} \ge 0, \sum w = (7/\vartheta)^k\}$. **Remarkable Structural Inversion (`#116`):** Strictly stronger for **unrestricted nonlinear** codes than arbitrary linear codes (because nonlinear shift-trees thin $\pm 2$-neighbors whereas linear `EF[5,3]_7` has $L_{w_{t_{\mathrm{opt}}}}(0) = 1.5744 > 1$!). Non-separable $(\pm 3, \pm 3)$ synergy strictly sharpens contraction at every block size: **`p = 2.0`: `0.810298 (k=1) -> 0.801621 (k=2) -> 0.789144 (k=3)`** ($\log_7 = -0.121695$, `98.3%` to white noise!); **`p = 1.5`: `1.003953 (>1) -> 0.994830 (<1) -> 0.981569 (<1)`** ($p_1^* = 1.509154 \to p_2^* = 1.488063 \to p_3^* < 1.46$). |
| **`Thm F10-Block-Duality`** | B1 | **Exact Finite-$k$ & $k \to \infty$ Limit of ALL Exact-$D_{\mathrm{act}}$ PSD Kernels (`#122` refined):** White-noise duality proves unconditionally for EVERY $k \ge 1$ and EVERY $w \in \mathcal{P}_k$: $\rho_k^{\mathrm{blk}}(p) := \max_{\xi \in \mathrm{mix1}^k \setminus \{0\}} \frac{|\lambda(\xi)|^p}{\psi_w(\xi)} \ge \frac{a_p^k - 1}{\vartheta(C_7)^k - 1}$ where $a_p := 1 + 2|\lambda(1)|^p + 2|\lambda(3)|^p$. For $p \le p_\infty^* = 1.15751317$ (incl. $p=1$), $(\rho_k^{\mathrm{blk}}(p))^{1/k} \ge a_p/\vartheta$ holds for ALL $k \ge 1$ (`1.05313734 > 1` at $p=1$); for ALL $p > 0$, $\liminf_{k \to \infty} (\rho_k^{\mathrm{blk}}(p))^{1/k} \ge a_p/\vartheta$ (`0.77576934` at $p=2$), pinning the ultimate boundary of `#114` Trap 2. |
| **`Thm F10-Cross`** | B1 | **Exact $(U_1, U_2, Y_2)$ Cross-Covariance Sign Split, Shift-Tree Variance Law, & `Trap R325-G10`:** Exact $\mathbb{Q}(\cos\frac{\pi}{7})$ identity $\phi_7(1)\lambda(1) \equiv a_*$ proves $\operatorname{Cov}(U_1, Y_2) = \sum_{\{0,\pm 1\}^n\setminus\{0\}} P_C(\xi)a_*^{c_1} \ge 0$ ALWAYS (`EF[5,3]_7`: exact `0`, `Cube_d3_M33`: `+0.1132`), whereas Galois-rotated $U_2$ gives $\operatorname{Cov}(U_2, Y_2) = \sum_{\mathrm{mix1}\setminus\{0\}} P_C(\xi)(+0.246980)^{c_1}(-0.445042)^{c_3}$: **POSITIVE** `+(0.182018)^n` on white noise, **ALMOST PERFECTLY ANTI-CORRELATED (`corr = -0.9785`)** on `EF[5,3]_7` (`-0.4634` on `Cube_d3_M33`), sign-preserved under shift-trees, and exponentially killed on $\mathrm{wt}(\xi) \ge \alpha_0 n$ (`<= 0.692021^{\alpha_0 n} D_act(\varepsilon)`). Certifies exact `Trap R325-G10` (`G_10 >= 7^{+0.2135 n}` ALREADY forced at achievable `R = 3.25884075`). |
| **`Thm F10-SecFloor`** | B1 | **Exact Lower Bound on Off-Diagonal Secondary Quietness Tail:** Applying $\mathbb{E}[N_3^2]/\mathbb{E}[N_3] \ge (3R/7)^n$ to $w_{t_1}$ ($t_1 = 2/3$) proves ANY rate-$\vartheta(C_7)$ independent set MUST carry off-diagonal secondary reading $\max_{x \in C_n}\sum_{x'\neq x}\prod_j w_{t_1}(x'_j - x_j) \ge (3 a_* \vartheta(C_7)/7)^n - a_*^n = \mathbf{0.78907131^n}(1 - o(1))$, explaining why Gilbert outer codes' $\eta < 1$ cannot approach `0`. |
| **`Thm F10-SZ-Fix`** | B2 | **Rigorous Strassen–Zuiddam Witness on `7 C_5 ⊔ H_27`, `8 C_5 ⊔ H_27`, & `15 C_5 ⊔ 2 H_27` (Self-Correction of Cycle 9's $\sqcup$ Slip):** Because $\Theta$ is *super*additive on $\sqcup$ (Alon 1998), `Theta(100 C_5 ⊔ H_27) <= 100 sqrt(5) + 7` is not proved. The exact binomial min-bound / Legendre-dual log-convex bound at crossing $p_* = 0.69254335$ rigorously proves $\Theta(7 C_5 \sqcup H_{27}) \le \mathbf{24.472052} < \min(24.652476, 24.500000)$, $\Theta(8 C_5 \sqcup H_{27}) \le \mathbf{26.843079} < 26.888544$, and $\Theta(15 C_5 \sqcup 2 H_{27}) \le \mathbf{51.339451} < 51.500000$ (`-0.312%` gap!), rigorously guaranteeing $\Phi^* \in \Delta(\mathcal{G})$ strictly beating BOTH $\vartheta$ AND $\mathcal{H}_f^{\mathbb{R}}$! Also certifies $\min_c \mathrm{rank}_{\mathbb{F}_p}(I + c A(H_{27})) = 7$ across all $p \in \{2, 3, 5, 7\}$. |
| **`Thm F10-Idem-Fit` & `F10-Spec-Unique`** | B2 | **Two 2-Line Algebraic Uniqueness Seals Around Haemers & Lovász:** (1) Scalar fitting $M_{uu} = 1, M_{uv} = c$ on non-edges is $\boxtimes$-closed **iff** $c \in \{0, 1\}$ (Haemers $I$ vs Lovász $J$), and fractional non-commutative idempotent algebra $\mathcal{A}(G)$ collapses identically to $\mathcal{H}_f^{\mathbb{F}}(G)$. (2) **Haemers $\mathrm{rank}(M)$ is the UNIQUE** sound ($g(1) \ge 1$), clique-normalized ($g(m) = 1\;\forall m \ge 1$), $\boxtimes$-submultiplicative ($g(xy) \le g(x)g(y)$) monotone singular-value sum $F_g(M) = \sum_i g(\sigma_i(M))$ on $I$-fitting matrices. |

---

## Part I — Highway B1: The Unified Unrestricted Nonlinear `Y_2` Engine

### 1.1 `Thm F10-Galois-Act`: Unrestricted Nonlinear Exact-$D_{\mathrm{act}}$ Block PSD Variance Collapse ($k = 1, 2, 3$)

Let $\mathcal{P}_k := \bigl\{w \in \mathbb{R}_{\ge 0}^{\mathbb{Z}_7^k} : w(0) = 1,\; w(-x) = w(x),\; \max_{x \neq 0} w(x) < 1,\; \widehat{w}(\xi) \ge 0\;\forall \xi,\; \sum_x w(x) = (7/\vartheta(C_7))^k\bigr\}$, and write $\psi_w(\xi) := \widehat{w}(\xi) / (7/\vartheta(C_7))^k \in [0, 1]$ with $\psi_w(0) = 1$.

**Theorem F10-Galois-Act (`mpmath.iv(50)` certified).** *For EVERY $k \ge 1$, EVERY $w \in \mathcal{P}_k$, and EVERY target rate $R = \vartheta(C_7) e^{-\varepsilon} < \Theta(C_7)$, Cycle 9's `Thm F9-Qw`(3) (shift-tree + Hamming thinning + Gilbert outer code) produces an unrestricted nonlinear independent set $C_n \subset C_7^{\boxtimes n}$ ($k \mid n$) of rate $R - o(1)$ satisfying $1 \le L_w(y) \le 1 + \eta^n$ on all $y \in C_n$, hence:*
$$\sum_{\xi \in \mathbb{Z}_7^n \setminus \{0\}} P_{C_n}(\xi) \prod_{\ell=1}^{n/k} \psi_w(\xi^{(\ell)}) \;\le\; (1 + \eta^n)\left(\frac{\vartheta(C_7)}{R}\right)^n - 1 \;=:\; D_{\mathrm{act}}(\varepsilon).$$
*Consequently, letting $\rho_k^{\mathrm{wt}}(p) := \inf_{w \in \mathcal{P}_k} \max_{\xi \in \mathrm{mix1}^k \setminus \{0\}} \bigl(|\lambda(\xi)|^p / \psi_w(\xi)\bigr)^{1/\mathrm{wt}(\xi)}$, every extensive-weight `mix1` frequency shell ($\mathrm{wt}(\xi) \ge \alpha_0 n$) obeys:*
$$\sum_{\substack{\xi \in \mathrm{mix1} \\ \mathrm{wt}(\xi) \ge \alpha_0 n}} P_{C_n}(\xi)\,|\lambda(\xi)|^p \;\le\; \bigl(\rho_k^{\mathrm{wt}}(p)\bigr)^{\alpha_0 n} \cdot D_{\mathrm{act}}(\varepsilon).$$

**Certified $k = 1 \to 2 \to 3$ Non-Separable Sharpening (`cycle10_frontier_cert_out.json` — ALL 49 & 343 DFT eigenvalues certified $\ge 0$ in `mpmath.iv(50)`!):**

| Block Dim $k$ | Nonzero Orbits | $\max_{x \neq 0} w(x)$ | $\rho_k^{\mathrm{wt}}(p = 1.5)$ | $\log_7 \rho_k^{\mathrm{wt}}(1.5)$ | $\rho_k^{\mathrm{wt}}(p = 2.0)$ | $\log_7 \rho_k^{\mathrm{wt}}(2.0)$ | Critical $p_k^*$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`k = 1`** (exact $t_{\mathrm{opt}} = 0.52604754$) | `2 / 3` | `0.291934 < 1` | `1.003953` (`> 1`) | `+0.002027` | **`0.81029845`** | `-0.108100` | `1.50915383` |
| **`k = 2`** (non-sep. $w(\pm 3, \pm 3) > 0$) | `14 / 24` | `0.300117 < 1` | **`0.99482952`** (`< 1`!) | `-0.002664` | **`0.80162087`** | `-0.113633` | `1.48806275` |
| **`k = 3`** (non-sep. $\mathbb{Z}_7^3$ witness) | `86 / 171` | `0.340331 < 1` | **`0.98156927`** (`< 1`!) | `-0.009560` | **`0.78914353`** | `-0.121695` | `< 1.46` |
| **`k -> inf` Limit** (`Thm F10-Block-Duality`) | — | — | `>= 0.89767686` | `-0.055430` | `>= 0.77576934` | `-0.130479` | `1.15751317` |

**Why Non-Separable Kernels Beat 1D Products:** At $k = 1$, $\mathcal{P}_1 = \operatorname{conv}\{w^{(1)}, w^{(2)}, w^{(3)}\}$ forces $w(\pm 3) = 0$ at optimality ($w^{(3)}$ hurts both $k = \pm 1$ and $k = \pm 3$). At $k = 2$, placing positive weight `w(+-3, +-3) = 0.010012` exploits `(-)(-) = +` non-separable synergy on `(+-1, +-1)` and `(+-3, +-3)` modes while keeping `max_{x != 0} w(x) = 0.300117 < 1` and `min_{xi} psi_w(xi) >= 9.72e-7 > 0`.

**Permanent `#116` Linear-vs-Nonlinear Regression Receipt (Structural Inversion!):** On an *arbitrary fixed linear code* $C = \ker(H)$, global scalar invariance $2V = V$ gives $t \prod_j \phi_7(v_j) + (1-t)\prod_j \phi_7(2v_j)$ — **NOT** the coordinatewise product $\prod_j(t\phi_7(v_j) + (1-t)\phi_7(2v_j))$! Indeed on `EF[5,3]_7` ($d_{\min}(V) = 4$), $L_{w_{t_{\mathrm{opt}}}}(0) = 1.574395 > 1 \implies \sum \psi_{t_{\mathrm{opt}}} = 0.844946 = 4.917 \times D_{\mathrm{act}}$ (`0.171844`), so naive $0.810298^4 D_{\mathrm{act}} = 0.074083 < 0.167697 = M_2^{(A_2)}$ fails by `2.264x` (while valid $0.810298^4 \sum \psi_{t_{\mathrm{opt}}} = 0.364258 \ge 0.167697$ holds). Matching `#121`'s `EF[5,3]_7^{\oplus m}` calibration (`log_7(M_2)/n = +0.015935 > 0`), `Thm F10-Galois-Act` is the **first theorem in Stages 1–26 strictly stronger for unrestricted nonlinear codes than for arbitrary linear codes**, because nonlinear shift-tree thinning explicitly suppresses $\pm 2$-neighbors to enforce $L_w(y) \le 1 + \eta^n$ everywhere!

---

### 1.2 `Thm F10-Block-Duality`: Exact Finite-$k$ and Asymptotic White-Noise Limit of $\mathcal{P}_k$

**Theorem F10-Block-Duality (`mpmath.iv(50)` certified, incorporating `#122` refinement).** *Define $a_p := 1 + 2|\lambda(1)|^p + 2|\lambda(3)|^p$ and $\rho_k^{\mathrm{blk}}(p) := \inf_{w \in \mathcal{P}_k} \max_{\xi \in \mathrm{mix1}^k \setminus \{0\}} \frac{|\lambda(\xi)|^p}{\psi_w(\xi)}$. Then for EVERY $k \ge 1$ and EVERY $p > 0$:*
$$\rho_k^{\mathrm{blk}}(p) \;\ge\; \frac{a_p^k - 1}{\vartheta(C_7)^k - 1}.$$
*Proof (2 lines):* Since $\sum_{\xi \in \mathbb{Z}_7^k} \psi_w(\xi) = 7^k w(0) / (7/\vartheta)^k = \vartheta(C_7)^k$ and $\psi_w(0) = 1$, we have $\sum_{\xi \neq 0} \psi_w(\xi) = \vartheta(C_7)^k - 1$. Summing $|\lambda(\xi)|^p \le \rho_k^{\mathrm{blk}}(p)\,\psi_w(\xi)$ over all $\xi \in \mathrm{mix1}^k \setminus \{0\}$ gives $a_p^k - 1 \le \rho_k^{\mathrm{blk}}(p)(\vartheta(C_7)^k - 1)$. $\blacksquare$

- **Exact Regimes (`#122` Regression Verified):**
  - For $p \le p_\infty^* = 1.157513172\dots$ ($a_p \ge \vartheta(C_7)$, incl. $p = 1$): $\frac{a_p^k - 1}{\vartheta^k - 1} \ge (a_p/\vartheta)^k$ holds for **ALL $k \ge 1$** (at $p = 1$: $(\rho_k^{\mathrm{blk}}(1))^{1/k} \ge \mathbf{1.05313734 > 1}$ for all $k \ge 1$, sealing direct $p = 1$ `Thm S26-C2-3` refutation via $\mathcal{P}_k$!).
  - For $p > p_\infty^*$ ($a_p < \vartheta(C_7)$): finite-$k$ ratios can dip below $a_p/\vartheta$ (verified at $k = 1, p = 10$: $\rho_1(10) = 0.033327 \in (0.024127 = \frac{a_{10}-1}{\vartheta-1},\; 0.318271 = \frac{a_{10}}{\vartheta})$), while $\liminf_{k \to \infty} (\rho_k^{\mathrm{blk}}(p))^{1/k} \ge a_p/\vartheta$ holds for **ALL $p > 0$** (`0.77576934` at $p = 2$, matching white noise!).

---

### 1.3 `Thm F10-Cross`, `Thm F10-SecFloor`, & `Trap R325-G10`

1. **`Thm F10-Cross` (Exact $(U_1, U_2, Y_2)$ Cross-Covariance Sign Split & Shift-Tree Law):**
   - Exact algebraic identity $\phi_7(1)\lambda(1) \equiv a_* = 0.554958132\dots$ (`diff in [-2.14e-50, +2.14e-50]`) proves for EVERY independent set $C \subset C_7^{\boxtimes n}$:
     $$\operatorname{Cov}(U_1, Y_2) \;=\; \sum_{\xi \in \{0,\pm 1\}^n \setminus \{0\}} P_C(\xi)\,a_*^{c_1(\xi)} \;\ge\; 0 \quad (\text{ALWAYS nonnegative!}),$$
     whereas Galois-rotated $U_2$ gives $\operatorname{Cov}(U_2, Y_2) = \sum_{\mathrm{mix1}\setminus\{0\}} P_C(\xi)(+0.246980)^{c_1}(-0.445042)^{c_3}$, which is **POSITIVE** `+(0.18201810)^n` on white noise, **ALMOST PERFECTLY NEGATIVE (`corr = -0.9785`)** on `EF[5,3]_7` (`Cov(U_1, Y_2) = 0`, `M_3 = 0`) and **`-0.4634`** on nonlinear `Cube_d3_M33` (`Cov(U_1, Y_2) = +0.01196`, `corr = +0.1132`, `M_3 = +0.1142`), and sign-preserved under shift-trees: $\mathbb{E}_{\text{tree}}[\operatorname{Cov}_{C_n}(U_2, Y_2)] = \operatorname{Cov}_A(U_2, Y_2)\frac{1 - 0.182018^n}{1 - 0.182018^d}$ (and $\mathbb{E}_{\text{tree}}[\operatorname{Var}_{C_n}(Y_2)] = \operatorname{Var}_A(Y_2)\frac{1 - 0.775769^n}{1 - 0.775769^d}$). Also verifies low-rate counterexample $C = \{0, 3\} \subset C_7$ (`M_3 = -0.110617 < 0`, matching `#119`).
2. **`Thm F10-SecFloor` (Exact Off-Diagonal Secondary Quietness Tail Floor):**
   - Averaging $N_3(y) = |C \cap (y + \{0, \pm 1\}^n)|$ over $y \in x + \{0, \pm 1\}^n$ gives $\frac{\mathbb{E}[N_3^2]}{\mathbb{E}[N_3]} = 1 + \frac{1}{|C|}\sum_{x \in C}\sum_{x' \neq x} \prod_j g_{1/3}(x'_j - x_j) \ge (3 R/7)^n$, where $g_{1/3} = (1, \frac{2}{3}, \frac{1}{3}, 0, 0, \frac{1}{3}, \frac{2}{3})$. Comparing against $w_{2/3} = (1, \frac{2}{3}a_*, \frac{1}{3}a_*, 0, 0, \frac{1}{3}a_*, \frac{2}{3}a_*)$ (`ratio = 1/a_* = 1.80193774`) proves for EVERY rate-$\vartheta(C_7)$ independent set:
     $$\max_{x \in C_n} \sum_{x' \in C_n \setminus \{x\}} \prod_{j=1}^n w_{2/3}(x'_j - x_j) \;\ge\; \left(\frac{3 a_* \vartheta(C_7)}{7}\right)^n - a_*^n \;=\; \mathbf{(0.78907131)^n}\bigl(1 - o(1)\bigr).$$
3. **`Trap R325-G10` (`mpmath.iv(50)` Guardrail):** Even at achievable rate $R = 3.2588407508$, the codeword crater $Y_2|_C \to 0$ forces $\mathbb{E}[(Y_2-1)^{10}] \ge 7^{-0.392895 n}$ vs white-noise Gaussian $7^{-0.606425 n}$, forcing $G_{10} \ge 7^{+0.213530 n}$ as $n \to \infty$ (proving Cycle 10's finite-$d$ `G_{10} < 1` is $\log_7(945)/5 = +0.704$, and any genuine proof MUST invoke $D_{\mathrm{act}}(\varepsilon) \to 0$, where $D_{\mathrm{act}}(3.25884) = 7^{+0.009194 n}$!).

---

## Part II — Highway B2: Rigorous Strassen–Zuiddam Witness & Uniqueness Seals

### 2.1 `Thm F10-SZ-Fix`: Rigorous `a C_5 ⊔ b H_27` Strassen–Zuiddam Witness (Self-Correction of Cycle 9's $\sqcup$ Slip)

**Honest Self-Correction:** In Cycle 9, we cited $\Theta(100 C_5 \sqcup H_{27}) \le 100\sqrt{5} + 7$; because Shannon capacity $\Theta$ is *super*additive on disjoint union $\sqcup$ (Alon 1998), $\Theta(G_1 \sqcup G_2) \le \Theta(G_1) + \Theta(G_2)$ does NOT hold in general (indeed the binomial min-bound on $100 C_5 \sqcup H_{27}$ peaks in the Lovász regime at $100\sqrt{5} + 9 = 232.607$).

**Theorem F10-SZ-Fix (`mpmath.iv(50)` certified).** *For any integers $a, b \ge 1$, expanding $\alpha((a C_5 \sqcup b H_{27})^{\boxtimes n}) = \sum_{k=0}^n \binom{n}{k} a^k b^{n-k} \alpha(C_5^{\boxtimes k} \boxtimes H_{27}^{\boxtimes (n-k)})$ and bounding each term by $\min(\vartheta, \mathcal{H}_f^{\mathbb{R}}) = \min(5^{k/2} 9^{n-k},\, 2.5^k 7^{n-k})$ yields by exact Legendre duality (verified primal = dual to $10^{-48}$):*
$$\Theta(a C_5 \sqcup b H_{27}) \;\le\; \min_{\theta \in [0, 1]} \Bigl(a\sqrt{5}^{1-\theta}(2.5)^\theta + b\,9^{1-\theta} 7^\theta\Bigr), \qquad p_* = \frac{\ln(9/7)}{\ln(9/7) + \ln(\sqrt{5}/2)} = 0.6925433526\dots$$

| Graph $a C_5 \sqcup b H_{27}$ | Optimal $\theta^*$ | Certified Upper Bound | $\vartheta$-Sum | $\mathcal{H}_f^{\mathbb{R}}$-Sum | Strictly Beats Both? |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **`7 C_5 ⊔ H_27`** | `0.71270887` | **`24.47205220`** | `24.65247584` | `24.50000000` | **YES (`-0.114%`)** |
| **`8 C_5 ⊔ H_27`** | `0.34473844` | **`26.84307889`** | `26.88854382` | `27.00000000` | **YES (`-0.169%`)** |
| **`15 C_5 ⊔ 2 H_27`** | `0.52258627` | **`51.33945063`** | `51.54101966` | `51.50000000` | **YES (`-0.312%`)** |

By Strassen's duality theorem $\Theta(G) = \min_{\Phi \in \Delta(\mathcal{G})} \Phi(G)$, there is **100% rigorously guaranteed** to exist a spectrum point $\Phi^* \in \Delta(\mathcal{G})$ strictly beating BOTH $\vartheta$ AND $\mathcal{H}_f^{\mathbb{R}}$ on $7 C_5 \sqcup H_{27}$, $8 C_5 \sqcup H_{27}$, and $15 C_5 \sqcup 2 H_{27}$! Additionally, exact finite-field Gaussian elimination certifies $\min_{c \in \mathbb{F}_p} \mathrm{rank}_{\mathbb{F}_p}(I + c A(H_{27})) = 7$ across all $p \in \{2, 3, 5, 7\}$.

---

### 2.2 `Thm F10-Idem-Fit` & `Thm F10-Spec-Unique`: Two 2-Line Algebraic Uniqueness Seals

1. **`Thm F10-Idem-Fit`:** A scalar fitting rule ($M_{uu} = 1$, $M_{uv} = c$ on non-edges) is closed under Kronecker product $\boxtimes$ iff $c^2 = c$ and $1 \cdot c = c \iff c \in \{0, 1\}$ (Haemers $I$-fitting vs Lovász $J$-fitting). Moreover, the monoidal idempotent-algebra representation dimension $\Phi_{\mathrm{idem}}^{\mathbb{F}}(G) = \inf \{d/r : P_u^2 = P_u \in M_d(\mathbb{F}),\, \mathrm{rk}(P_u) \ge r,\, P_u P_v = 0 \text{ on non-edges}\}$ equals fractional Haemers rank $\mathcal{H}_f^{\mathbb{F}}(G)$ identically (via $P_u = V_u W_u^T$ fitting $G \circ \overline{K_r}$).
2. **`Thm F10-Spec-Unique`:** Let $F_g(M) := \sum_i g(\sigma_i(M))$ be ANY monotone singular-value sum on $I$-fitting matrices that is sound ($g(1) \ge 1$), clique-normalized ($g(m) = 1\;\forall m \ge 1$ so $F_g(J_m) = 1$), and $\boxtimes$-submultiplicative ($g(xy) \le g(x)g(y)$ for all $x, y > 0$). For every $y \in (0, 1)$, picking an integer $m \ge 1/y$ forces $1 \le g(1) \le g(my) \le g(m)g(y) = g(y) \le g(1) = 1 \implies g(y) \equiv \mathbf{1}_{y > 0}$. Thus **Haemers $\mathrm{rank}(M)$ is UNIQUE!**

---

## Endgame Synthesis — Exact Surviving Path to $\Theta(C_7) < \vartheta(C_7)$

Across Cycles 8–10, our Highway B1 & B2 campaigns have systematically mapped and sealed every 1-point, unweighted 2-point Parseval, 1D hypercontractive, pure $k$-block PSD variance (`Thm F10-Block-Duality`), $\vartheta$-dominated Semiring Envelope (`Thm F9-Env`), $\boxtimes$-closed order-$s$ support-tensor (`Thm F9-TensorS`), and clique-normalized singular-value sum (`Thm F10-Spec-Unique`) obstruction. What remains **unsealed and razor-sharp** for solving unrestricted $\Theta(C_7)$:
1. **Multi-Point $\{0, 1\}$-Idempotence + $D_{\mathrm{act}}(\varepsilon) \to 0$ Crater Obstruction:** Coupling `Thm F10-Galois-Act` (extensive-weight `mix1` variance $\le 0.7891^{\alpha_0 n} D_{\mathrm{act}}(\varepsilon)$), `Thm F10-Cross` (`Cov(U_2, Y_2) < 0` odd-$c_3$ parity dominance vs white noise's `+0.1820^n`), `Thm F1-A`'s `0/19` odd-$\pm 3$ parity Ward, and exact $\{0, 1\}$-convolution $\widehat{1_C} * \widehat{1_C} = 7^n \widehat{1_C}$ to bound connected $2k$-point `mix1` cumulants $\kappa_{2k}(Y_2)$ ($2k \ge 8, 10$) strictly below the crater floor $7^{-0.383701 n}$ ONLY when $D_{\mathrm{act}}(\varepsilon) \to 0$ (failing cleanly at `R = 3.25884`).
2. **Non-Spectral / Non-Support Semiring Homomorphisms $\Phi^* \in \Delta(\mathcal{G})$:** Constructing an explicit valuation witnessing `Thm F10-SZ-Fix` on `7 C_5 ⊔ H_27` / `15 C_5 ⊔ 2 H_27` outside ALL scalar-fitting, order-$s$ support-tensor, and monotone spectral-sum families!

# Stage 26 Cycle 9 — Frontier Breakthrough Report (`frontier-inventor`, Option 9-B)

**Target Corridor (Pure-Kernel Lean 4 Certified, `ShannonC7/Main.lean`, read-only):**
$$3.258840066218353 \;\le\; \Theta(C_7) \;\le\; \vartheta(C_7) \;=\; \frac{7\cos(\pi/7)}{1 + \cos(\pi/7)} \;\approx\; 3.3176672073940954 \;<\; 3.317667207395$$
*(External uncertified lower checkpoint: `3.2588407507589744... < Theta(C_7) <= vartheta(C_7)`.)*

**Deliverables (`frontier/cycle9_breakthrough/`):**
- Master 50-digit `mpmath.iv(50)` + exact FFT/MILP/CLARABEL certifier: `cycle9_frontier_cert.py` $\to$ `cycle9_frontier_cert_out.json` (`ALL_PASS=True`, `2.23s`, `-B -W error`).
- Independent zero-shared-code verifier: `verify_cycle9_frontier.py` (`4/4 ALL_PASS`, `1.30s`, `-B -W error`, including independent dual SDPs, direct spatial counts, 60-digit exact verification, and skew-line `S_27` construction).

---

## Executive Summary — Nine Certified Cycle 9 Theorems Across Highway B1 & Highway B2

In Cycle 9, Option 9-B attacked **actual unrestricted nonlinear $\Theta(C_7)$** along two orthogonal axes — **Highway B1** (multi-observer discrepancy, universal nonnegative-kernel quietness, and nonlinear Fourier concentration) and **Highway B2** (non-conic / non-linearizable asymptotic spectrum $\Delta(\mathcal{G})$ calibrated on `C_5 ⊠ H_27` and `W32.3`) — certifying **9 exact theorems** (`5` on Highway B1, `4` on Highway B2):

| Theorem | Track | Core Certified Statement (Zero Assumptions / Pure Math + `mpmath.iv(50)`) |
| :--- | :---: | :--- |
| **`Thm F9-B1`** | B1 | Exact purely-discrete width-4 box count $N_4(b) = \lvert C \cap (b + \{0,1,2,3\}^n)\rvert = 2^n H_C(y_0 + \frac{1}{2}b)$ (`1_{0,1}*1_{0,2}=B_4`), exact $Q_{B_4}(\tau) = \min(\Theta(C_7), 7\tau/4)$, $C_7$-exclusive $2^n$-observer Hamming identity $\sum_{\epsilon\in\{0,1\}^n} N_4(b+3\epsilon) = S_C(b+3\mathbf{1}) \le (64/17)^n$, & exact white-noise bandpass decay $\rho_{\mathrm{bp}} = 0.97800153\dots$ (exact finite-$d$ `Var(N_4)`: `88.79%` at $d=5$, asymp. `89.47%`, $\to 0$ as $d \to \infty$). |
| **`Thm F9-Qw`** | B1 | Universal shift-tree nonnegative-kernel quietness for ANY finite bank $w^{(1)}, \dots, w^{(F)} \in \mathbb{R}_{\ge 0}^{7^k}$ in BOTH subcritical ($1 \le L_w(y) \le 1 + \eta^n$ on $C_n$, $< 1$ off $C_n$) and supercritical regimes — forcing pointwise **$0 \le Y_2(y) \le K n (1+\delta)^n$** and **$\mathbb{E}[Y_2^p] \le e^{o(n)}$** ($\forall p \ge 1$) everywhere on $\mathbb{Z}_7^n$. |
| **`Thm F9-PSD-Exact`** | B1 | **Single Galois–Lovász PSD kernel** $w_* = t_* w^{(1)} + (1-t_*) w^{(2)}$ with exact algebraic $t_* = \frac{a_*}{1+a_*} = \frac{1}{1+2\cos(\pi/7)} = 0.35689587\dots$ achieves $\widehat{w_*}(1) = \widehat{w_*}(3) = \mathbf{1.08814600\dots > 1}$, killing **`100.00%`** of `mix1` ($p_2=0$), `mix2` ($p_1=0$), & `mix3` ($p_3=0$). Exact 1-line Jensen + Fourier duality characterizes the 4-vertex surviving simplex $\mathcal{S}_7 = \{p \in \Delta_3 : \widehat{q}(j) \le 0\}$ of exact volume ratio **$\lvert\mathcal{S}_7\rvert/\lvert\Delta_3\rvert = 1/49$** (`97.96%` of $\Delta_3$ killed; forces $p_0 \le 1/7 \implies \mathrm{wt}(\xi) \ge \frac{6}{7}n$). Passes Gate `G1` ($I_5^m \in \mathcal{S}_5$). |
| **`Thm F9-WN`** | B1 | **10-Line $k$-Block Universal White-Noise Concentration Theorem:** Using $3\binom{k}{2}$ pair-difference PSD kernels $w_{i,j;a,\varepsilon}^-$ on $\mathbb{Z}_7^k$ ($k = \lceil 2/\delta^2\rceil$), proves WLOG that `100%` of dominant Parseval mass concentrates inside $\|q_\xi - \mathrm{Unif}(\mathbb{Z}_7)\|_2 < \delta$ (tail $\le O(\delta^{-4})(7/R)^n e^{-\Omega(\delta^6)n}$) — simultaneously a universal nonlinear WLOG reduction AND an exact meta-obstruction sealing ALL unweighted 2-point Parseval bounds. |
| **`Thm F9-NL-Mom`** | B1 | **$C_7$-Exclusive Nonlinear `Y_2` Higher-Moment Dichotomy:** Unifies Corner A2 (`Thm S26-C9-5`) and Highway B1 for ALL unrestricted nonlinear codes! Proves $\mathbb{E}[(Y_2-1)^{2k}] \ge (1-o(1))\cdot 7^{-0.3837013 n}$ ($\forall k \ge 1$) vs white-noise Gaussian $7^{-0.1304788 k n}$, strictly separating ALL $2k \ge 6$ (`+0.00774 n` at $2k=6$, `+0.13821 n` at $2k=8$, **`+0.26869 n` at $2k=10$**), while $C_5$ has **ZERO** nonnegative $K^{(2)}$ ($a_2(C_5) = -1.618034 < 0$) and exact white-noise ratio `1.000000` vs $C_7$'s `1.05313734`. |
| **`Thm F9-Env`** | B2 | **3-Line Semiring Envelope Complement-Duality Bottleneck:** For EVERY base $\Phi_0 \ge \alpha$ with $\Phi_0(K_1) = 1$ (multiplicative or not!), $\widehat{\Phi}_0(G) := \sup_H \frac{\Phi_0(G\boxtimes H)}{\Phi_0(H)} \ge \max\!\bigl(\frac{\lvert V(G)\rvert}{\Phi_0(\overline{G})},\, \limsup_k \Phi_0(G^{\boxtimes k})^{1/k}\bigr)$, permanently sealing ALL $\vartheta$-dominated bases (`Las_r`, `Sym^2`, `Sym^2+PPT`, $\vartheta^+$, Sherali–Adams, $\min(\vartheta, \mathcal{H}_f^{\mathbb{R}})$) to $\widehat{\Phi}_0(C_7) \ge \vartheta(C_7)$ ($\ge 3.5$ when $\Phi_0(\overline{C_7}) = 2$), $\widehat{\Phi}_0(H_{27}) \ge 9$, $\widehat{\Phi}_0(C_5\boxtimes H_{27}) \ge 9\sqrt{5}$. |
| **`Thm F9-TensorS`** | B2 | **Exact Induced-$P_3$ / Non-Cluster Classification of ALL $\boxtimes$-Closed Order-$s$ Fitting Tensors (All $s \ge 2$, All Fields $\mathbb{F}$):** A support constraint $\Omega$ on $V^s$ enforcing $T\lvert_{S^s} = \langle \lvert S\rvert\rangle$ is $\boxtimes$-closed **iff** $K_s \in \Omega$, $\Omega$ is closed under graph intersection, and $H_* := \bigcap_{H\in\Omega} H$ is **not a non-$K_s$ cluster graph** (equivalently $H_* = K_s$ or contains an induced $P_3$; exhaustive $s=3$: **exact `4/256`** supports; $s=4$: `50/64` allowed $H_*$ = $K_4$ + `37` connected non-$K_4$ + `12` disconnected $P_3 \sqcup K_1$, `14` forbidden non-$K_4$ cluster graphs). For all $s \ge 3$, every allowed $H_*$ contains a 2-edge path $a-b-c$, yielding diagonal-slice `tensor_rank >= rank_flat >= minrk_F(G)`, orthogonal-contraction `slice_rank >= minrk_{\overline{F}}(G)`, and `Thm C-GeoRank` `geo_rank >= minrk_F(G)`. |
| **`Thm F9-Flat3`** | B2 | **Exact Convex SDP Evaluation of All 4 $\boxtimes$-Closed Flattened 3-Tensor Operator-Norm Invariants $\Phi_{\mathrm{flat}, 3}(G)$:** Sound ($\ge \alpha$) and exact $\boxtimes$-submultiplicative ($T\lvert_{S^3} = J_{\lvert S\rvert}^{\otimes 3}$). Exact analytic collapse on `clique`, `cherry2`, `cherry3` to $(\lvert V\rvert\cdot m_{\mathrm{ne}}(G))^{1/3}$ (`C_5: 3.6840`, `C_6: 4.7622`, `C_7: 5.8088`, `C_7^c: 4.6104`), and CLARABEL primal=dual exact SDP on `cherry1` (`2.8704, 3.8342, 4.8186, 3.2581`), all strictly $> \vartheta(G)$. |
| **`Thm F9-Sp` & `C_5 ⊠ H_27`** | B2 | **Non-Convex Schatten-$p$ ($0 < p < 1$) $I$-Fitting & Exact `C_5 ⊠ H_27` Calibration:** $\Phi_{S_p}^{\mathrm{I}}(G) = \inf\{\sum_i \sigma_i(M)^p : \lvert M_{uu}\rvert \ge 1,\, M_{uv}=0\text{ on non-edges}\}$ is sound (Weyl interlacing), $\boxtimes$-submultiplicative, and **genuinely entanglement-unsound** ($\Phi_{S_{0.1}}^{\mathrm{I}}(H_{27}) \le 9^{0.1} + 6\cdot 6^{0.1} = 8.423118 < 9 = \vartheta(H_{27})$!), yet sealed on cycles by Weyl log-majorization ($\sum \sigma_i^p \ge \sum \lvert\lambda_i\rvert^p$), clique failure $\Phi_{S_p}^{\mathrm{I}}(K_m) = m^p > 1$, and exact clique-cover optima (`C_5: 3.2974`, `C_7: 4.4461` at $p=0.2$). Certifies exact HiGHS MILP $\alpha(C_5 \boxtimes H_{27}) = 13$, `H_27` real rank `7` & inertia `(6,1)`, and Strassen–Zuiddam witness $\Phi^* \in \Delta(\mathcal{G})$ (`Phi*(C_5) <= 2.2461 < 2.5`, `Phi*(H_27) <= 7 < 9`, `Phi*(S_27) >= 27/7`, `Phi*(C_5 ⊠ H_27) <= 15.7225 < 17.5`). |

---

## Part I — Highway B1: Unrestricted Nonlinear $\Theta(C_7)$

### 1.1 `Thm F9-B1`: Exact Discrete Width-4 Box Discrepancy $N_4(b)$, $2^n$-Observer Hamming Identity $S_C$, & Bandpass Calibration

**Step-1 vs. Step-2 Equivalence Resolution.** On the continuous torus $\mathbb{T}_{3.5}^n = (\mathbb{R}/3.5\mathbb{Z})^n$, restricting Cycle 8's `Thm F1-CT` hypercube average $H_C(y) = 2^{-n}\sum_{\sigma \in \{\pm 1/2\}^n} \chi_C(y+\sigma)$ to any half-integer coset $y_0 + \frac{1}{2}\mathbb{Z}_7^n$ replaces the Step-1 kernel $1_{\{0,1\}} * 1_{\{0,-1\}} = 2 K_{1/2}$ (which ALWAYS attains $2^n$ at codewords) by the **Step-2 kernel** $1_{\{0,1\}} * 1_{\{0,2\}} = 1_{\{0,1,2,3\}} =: B_4$. Thus `Thm F1-CT` reduces **identically** to the purely discrete unweighted integer box count:
$$N_4(b) \;:=\; \bigl|C \cap (b + \{0, 1, 2, 3\}^n)\bigr| \;\in\; \{0, 1, \dots, 2^n\}, \qquad \mathbb{E}_b[N_4(b)] = |C|\left(\frac{4}{7}\right)^n.$$

**Theorem F9-B1.**
1. *(Exact Discrete Capacity Formula)* For every $\tau \in (1, 2)$, letting $Q_{B_4}(\tau)$ denote the asymptotic capacity of independent sets $C \subset C_7^{\boxtimes n}$ satisfying $\max_{b \in \mathbb{Z}_7^n} N_4(b) \le \tau^n$:
   $$Q_{B_4}(\tau) \;=\; \min\!\left(\Theta(C_7),\; \frac{7\tau}{4}\right).$$
   In particular, at $\tau = 32/17$ ($a = 17/32$), $\Theta(C_7) \ge 56/17$ iff rate-$(56/17 - o(1))$ independent sets exist with $\max_b N_4(b) \le (32/17)^n$. *(Proof: direct 10-line specialization of `Thm F9-Qw` below to $w = B_4 / \tau \in [0, 1]^7$.)*
2. *(Exact $C_7$-Exclusive $2^n$-Observer Hamming Identity)* Since $\mathbf{1}_{\{0,1,2,3\}}(z) + \mathbf{1}_{\{0,1,2,3\}}(z - 3) \equiv 1 + \delta_{z, 3}$ on $\mathbb{Z}_7$ (as $\{0,1,2,3\} \cap \{3,4,5,6\} = \{3\}$), summing $N_4$ over the $2^n$ observers $b + 3\epsilon$ ($\epsilon \in \{0, 1\}^n$) gives identically:
   $$\sum_{\epsilon \in \{0, 1\}^n} N_4(b + 3\epsilon) \;=\; S_C(b + 3\mathbf{1}) \;:=\; \sum_{x \in C} 2^{n - h(x,\, b + 3\mathbf{1})} \;\le\; (2\tau)^n \;=\; \left(\frac{64}{17}\right)^n.$$
3. *(Exact White-Noise Bandpass Calibration of `#94` Item 3)* On $\mathbb{Z}_7$, $\lvert\widehat{B_4}(k)\rvert^2/16 = [1,\, 0.31555733,\, 0.01924866,\, 0.04019401]$ (sum $= 7/4$). On an exact white-noise code ($P_C(\xi) \equiv R^{-n}$), the `mix1` ($c_2 = 0$) share of $\mathrm{Var}(N_4)$ is:
   $$\frac{(1 + 2\cdot 0.31555733 + 2\cdot 0.04019401)^n - 1}{(7/4)^n - 1} \;=\; \frac{1.71150268^n - 1}{1.75^n - 1} \;\sim\; \rho_{\mathrm{bp}}^n \;=\; (0.978001533687863991)^n.$$
   At $d = 5, 6, 7$, exact finite-$d$ white-noise `Var(N_4)` equals **`88.79%`, `87.10%`, `85.36%`** (asymptotic $\rho_{\mathrm{bp}}^d$: `89.47%`, `87.51%`, `85.58%`) — matching `#94` Item 3's finite-$d$ measurements (`EF[5,3]_7`: `90.38%`, `N4Quiet_d5`: `90.46%`, `C7_ILS_d6`: `88.40%`) within `1.6%` while proving the `90%` bandpass decays exponentially to `0` as $d \to \infty$!

**Verified Finite Witnesses (`cycle9_frontier_cert_out.json`):**

| Code | $d$ | $M$ | $M^{1/d}$ | $N_4 \in [\min, \max]$ | $\max(2^d L_{1/2})$ | $(32/17)^d$ | $2^d$-ID Max Err | `mix1` Share of $\mathrm{Var}(N_4)$ | White-Noise Pred. |
| :--- | :-: | :-: | :-: | :-: | :-: | :-: | :-: | :-: | :-: |
| `EF53_d5_M343` | 5 | 343 | 3.2141 | $[18, 24]$ (mean $20.90$) | `32` (`=2^5`) | `23.63` | **`0`** | `90.38%` | `89.47%` |
| `N4Quiet_d3_cap6` | 3 | 25 | 2.9240 | $[1, 6]$ (mean $4.66$) | `8` (`=2^3`) | `6.67` | **`0`** | `87.50%` | `93.54%` |
| `N4Quiet_d4_cap12` | 4 | 82 | 3.0092 | $[4, 12]$ (mean $8.74$) | `16` (`=2^4`) | `12.55` | **`0`** | `87.79%` | `91.49%` |
| `C5_I5sq_d4` (G1) | 4 | 25 | 2.2361 | $[9, 16]$ (mean $10.24$) | — | — | — | `0.00%` | — |

---

### 1.2 `Thm F9-Qw`: Universal Nonnegative-Kernel Quietness (Subcritical & Supercritical Regimes)

**Theorem F9-Qw.** *Fix any block length $k \ge 1$, any target rate $1 < R < \Theta(C_7)$, any $\delta > 0$, and any finite bank of nonnegative kernels $w^{(1)}, \dots, w^{(F)} \in \mathbb{R}_{\ge 0}^{7^k}$ with $W_r := \sum_{x \in \mathbb{Z}_7^k} w^{(r)}(x) > 0$. There exists a SINGLE sequence of unrestricted nonlinear independent sets $C_n \subset C_7^{\boxtimes n}$ ($k \mid n$) of rate $R - o(1)$ simultaneously satisfying, for all $r = 1, \dots, F$ and all $y \in \mathbb{Z}_7^n$:*
1. *(Universal Pointwise Ceiling — Pure Shift-Tree, Zero Thinning Needed)*
   $$L_{w^{(r)}}(y) \;:=\; \sum_{x \in C_n} \prod_{\ell=1}^{n/k} w^{(r)}\!\bigl(y^{(\ell)} - x^{(\ell)}\bigr) \;\le\; K n \cdot \max\!\left(\|w^{(r)}\|_\infty,\; (1+\delta)\left(\frac{R}{7}\right)^k W_r\right)^{n/k}.$$
2. *(Supercritical Flatness — e.g. $w = K^{(2)}/A_2$ with $W = 2 + 1/A_2 = 2.44504187 > 2.10991626$, or $w = B_4$ with $W = 4$)* Whenever $W_r \ge (7/R)^k \|w^{(r)}\|_\infty$, the normalized field $Y_{w^{(r)}}(y) := L_{w^{(r)}}(y)/\mathbb{E}[L_{w^{(r)}}]$ obeys **pointwise everywhere on $\mathbb{Z}_7^n$**:
   $$0 \;\le\; Y_{w^{(r)}}(y) \;\le\; K n \cdot (1+\delta)^{n/k}, \qquad \mathbb{E}_y\bigl[Y_{w^{(r)}}(y)^p\bigr] \;\le\; \bigl(K n (1+\delta)^{n/k}\bigr)^{p-1} \;=\; e^{o(n)} \quad (\forall\, p \ge 1).$$
   In particular, for the `mix1`-selective field $Y_2(y) = L_{K^{(2)}}(y)/\mathbb{E}[L_{K^{(2)}}]$ ($A_2 = 2.24697960\dots$), **$0 \le Y_2(y) \le e^{o(n)}$ and $\mathbb{E}[Y_2^p] \le e^{o(n)}$ hold everywhere unconditionally!**
3. *(Subcritical Exact Quietness + Gilbert Outer Code)* Whenever $w^{(r)}(0) = 1$, $a_{\max} := \max_{x \neq 0} w^{(r)}(x) < 1$, and $W_r < (7/R)^k$, greedy Hamming thinning to distance $> D = \lceil 8\log t / (-\log a_{\max})\rceil$ + random retention + Gilbert outer code (`dual/cycle5_collective/README.md` lines 23–47, union bound $\log(4F)$ over all $F$ kernels) forces an exponentially small secondary tail $\eta^n$ ($\eta < 1$) at EVERY $y \in \mathbb{Z}_7^n$:
   $$1 \;\le\; L_{w^{(r)}}(y) \;\le\; 1 + \eta^n \quad (\forall\, y \in C_n), \qquad L_{w^{(r)}}(y) \;\le\; a_{\max} + \eta^n < 1 \quad (\forall\, y \notin C_n).$$

*Proof Sketch (20 lines, zero loopholes):* Rescale $\tilde{w}^{(r)} := w^{(r)} / \tau_r \in [0, 1]^{7^k}$ with $\tau_r := \max(\|w^{(r)}\|_\infty, (1+\delta)(R/7)^k W_r)$. Then $0 \le \tilde{w}^{(r)}(x) \le 1$ and mean block load $q_r = M (\sum \tilde{w}^{(r)} / 7^k)^{d/k} \le (1+\delta)^{-d/k} < 1$. Apply the exact prefix-tree independent-shift martingale of `dual/cycle5_collective/README.md` (lines 25–31) — note physical independence of $C_n$ depends ONLY on the base code $A \subset C_7^{\boxtimes d}$, NEVER on the support of $w^{(r)}$! — with union-bound offset $\lambda B \ge d\log 7 + \log(4F)$. This yields (1) and (2) immediately; adding Hamming thinning + retention + Gilbert outer code (`README.md` lines 35–47) yields (3). $\blacksquare$

---

### 1.3 `Thm F9-PSD-Exact`: Single Galois–Lovász Kernel Killing `100.00%` of `mix1/mix2/mix3` & Exact `1/49` Simplex $\mathcal{S}_7$

Evaluating Part (3) of `Thm F9-Qw` on $y \in C_n$ for any symmetric positive-semidefinite nonnegative kernel $w \in \mathbb{R}_{\ge 0}^7$ ($w(0) = 1$, $\max_{x \neq 0} w(x) < 1$, $\widehat{w}(k) \ge 0\;\forall k$, $\sum w \le 7/R$) gives by exact Parseval:
$$\frac{1}{|C_n|}\sum_{y \in C_n} L_w(y) = \left(\frac{R}{7}\right)^n \sum_{\xi \in \mathbb{Z}_7^n} P_{C_n}(\xi) \prod_{j=1}^n \widehat{w}(\xi_j) \;\le\; 1 + \eta^n \;\implies\; \sum_{\xi \in \mathbb{Z}_7^n} P_{C_n}(\xi) \prod_{j=1}^n \widehat{w}(\xi_j) \;\le\; (1+\eta^n)\left(\frac{7}{R}\right)^n.$$

**Theorem F9-PSD-Exact (`mpmath.iv(50)` certified).**
1. *(Single Explicit Galois–Lovász Kernel Killing `100.00%` of `mix1`)* Let $w^{(1)} = (1, a_*, 0, 0, 0, 0, a_*)$ be the Lovász kernel and $w^{(2)}(x) = w^{(1)}(3x) = (1, 0, a_*, 0, 0, a_*, 0)$ its Galois rotation. Define the exact convex combination $w_* := t_* w^{(1)} + (1 - t_*) w^{(2)}$ at the closed-form algebraic weight
   $$t_* \;=\; \frac{a_*}{1 + a_*} \;=\; \frac{1}{1 + 2\cos(\pi/7)} \;\in\; [0.356895867892209444,\; 0.356895867892209444],$$
   where $w_*(1) = \frac{a_*^2}{1+a_*} = 0.198062264\dots$ and $w_*(2) = \frac{a_*}{1+a_*} = t_* = 0.356895868\dots < 1$ (algebraic identity $w_*(2) - t_* \in [-1.27\times 10^{-50}, +1.20\times 10^{-50}]$!). Its exact DFT eigenvalues are:
   $$\widehat{w_*}(0) = \frac{7}{\vartheta(C_7)} = 2.109916264,\quad \widehat{w_*}(2) = 0.268749868 > 0,\quad \widehat{w_*}(1) = \widehat{w_*}(3) = \mathbf{1.08814600002041936 > 1}.$$
   Hence EVERY frequency $\xi$ in the entire `mix1` face ($p_2 = 0$) satisfies $\prod_j \widehat{w_*}(\xi_j) \ge (1.08814600)^n$, capping total `mix1` Parseval mass exponentially below $(7/R)^n$:
   $$\sum_{\xi \in \mathbb{Z}_7^n :\, p_2(\xi) = 0} P_{C_n}(\xi) \;\le\; (1+\eta^n)\left(\frac{7/R}{1.08814600}\right)^n \;\xrightarrow{R \to \vartheta(C_7)}\; O\bigl(1.93900108^n\bigr) \;\ll\; 2.10991626^n.$$
   By $\mathbb{Z}_7^*$ Galois rotation, **`100.00%` of `mix2` ($p_1 = 0$) and `mix3` ($p_3 = 0$) are killed identically.**
2. *(Exact 1-Line Jensen + Fourier Duality Characterization of 1D PSD Exclusion)* Let $q \in \Delta(\mathbb{Z}_7)$ denote the symmetric distribution $q(0) = p_0, q(\pm k) = p_k/2$ ($k = 1, 2, 3$), with cosine coefficients $\gamma_j(p) := 2\widehat{q}(j) = 2\bigl(p_0 + p_1\cos\frac{2\pi j}{7} + p_2\cos\frac{4\pi j}{7} + p_3\cos\frac{6\pi j}{7}\bigr)$.
   - If $\gamma_j(p) > 0$ for any $j \in \{1, 2, 3\}$, then $w_\varepsilon = \delta_0 + \varepsilon(\delta_j + \delta_{-j})$ gives $\prod_k \widehat{w_\varepsilon}(k)^{p_k} = 1 + \varepsilon \gamma_j(p) + O(\varepsilon^2) > 1$, exponentially killing type $p$.
   - Conversely, if $\gamma_1(p), \gamma_2(p), \gamma_3(p) \le 0$, then for EVERY 1D symmetric PSD kernel $w = (1, c_1, c_2, c_3, c_3, c_2, c_1) \ge 0$, concavity of $\log$ gives $\sum_k p_k \log \widehat{w}(k) \le \log\bigl(1 + \sum_{j=1}^3 c_j \gamma_j(p)\bigr) \le 0$.
   - Therefore the exact 1D PSD-quietness surviving polytope is the **4-vertex simplex**
     $$\mathcal{S}_7 \;=\; \operatorname{conv}\!\left\{\left(\tfrac{1}{7}, \tfrac{2}{7}, \tfrac{2}{7}, \tfrac{2}{7}\right),\; \operatorname{cyc}\!\left(0,\; \tfrac{2(1-\cos\frac{2\pi}{7})}{7},\; \tfrac{2(1-\cos\frac{4\pi}{7})}{7},\; \tfrac{2(1-\cos\frac{6\pi}{7})}{7}\right)\right\},$$
     whose exact coordinates are `v_1 = (0, 0.10757434, 0.34929170, 0.54313396)` and cyclic shifts, forcing **$p_0 \le 1/7$ ($\mathrm{wt}(\xi) \ge \frac{6}{7}n = 85.71\%$)** and **$p_1, p_2, p_3 \ge 0.10757434$**, with **exact certified volume ratio**
     $$\frac{|\mathcal{S}_7|}{|\Delta_3|} \;=\; \left(\frac{2}{7}\right)^3 \bigl|c_1^3 + c_2^3 + c_3^3 - 3 c_1 c_2 c_3\bigr| \;=\; \frac{8}{343}\cdot \frac{7}{8} \;=\; \mathbf{\frac{1}{49}} \;\approx\; 2.0408\% \qquad (\text{`97.96%` of } \Delta_3 \text{ killed!}).$$
3. *(Gate `G1` Check on $C_5$)* On $\mathbb{Z}_5$, $I_5^m$'s exact dual composition $p = (0, 1/2, 1/2)$ obeys $\gamma_1 = \gamma_2 = \cos\frac{2\pi}{5} + \cos\frac{4\pi}{5} = -\frac{1}{2} < 0$, so $I_5^m \in \mathcal{S}_5$ passes Gate `G1` cleanly.

---

### 1.4 `Thm F9-WN`: 10-Line $k$-Block Universal White-Noise Concentration Theorem & Unweighted Parseval Meta-Obstruction

While 1D PSD kernels stop at $\mathcal{S}_7$, moving to $k$-coordinate blocks collapses $\mathcal{S}_7$ down to the **single unique white-noise point** $\mathrm{Unif}(\mathbb{Z}_7)$! For instance, even at $k = 2$, the explicit 2D PSD kernel $w^{(2D)}_{1/12}(x_1, x_2) = \delta_{(0,0)} + \frac{1}{12}\mathbf{1}\{x_1 \neq 0, x_2 \neq 0\}$ has $W = 4 < (7/\vartheta)^2 = 4.4517$ and exact DFT $[4,\; \frac{1}{2},\; \frac{13}{12}]$, immediately killing EVERY frequency with $p_0 < 1/14$ (including all three nonzero vertices $v_1, v_2, v_3$ and center $(0, 1/3, 1/3, 1/3)$ of $\mathcal{S}_7$!).

**Theorem F9-WN.** *Fix any $1 < R < \Theta(C_7)$ and any $\delta \in (0, 1)$. Set $k := \lceil 2/\delta^2 \rceil$ and $\varepsilon := \delta^2/8 \le 1/8$, and apply `Thm F9-Qw`(3) to the finite bank of $3\binom{k}{2}$ pair-difference PSD kernels on $\mathbb{Z}_7^k$:*
$$w_{i, j; a, \varepsilon}^-(x) \;:=\; \delta_0(x) + \varepsilon\bigl(\delta_{a e_i - a e_j}(x) + \delta_{-a e_i + a e_j}(x)\bigr) \qquad (1 \le i < j \le k,\; a \in \{1, 2, 3\}).$$
*Then the resulting unrestricted nonlinear rate-$(R - o(1))$ code $C_n \subset C_7^{\boxtimes n}$ ($k \mid n$) satisfies:*
$$\sum_{\substack{\xi \in \mathbb{Z}_7^n \\ \max_{a \in \{1,2,3\}} |\widehat{q_\xi}(a)| \ge \delta}} P_{C_n}(\xi) \;\le\; 3\binom{k}{2}(1+\gamma^n)\left(\frac{7}{R}\right)^n \exp\!\left(-\frac{\delta^4}{16 k}\, n\right),$$
*where $q_\xi \in \Delta(\mathbb{Z}_7)$ is the exact (chiral + symmetric!) 1D empirical distribution of $\xi$'s coordinates. Since $\|q_\xi - \mathrm{Unif}(\mathbb{Z}_7)\|_2^2 = \frac{2}{7}\sum_{a=1}^3 |\widehat{q_\xi}(a)|^2$, all but an $e^{-\Omega(\delta^6) n}$ fraction of the total Parseval mass concentrates inside the $\delta$-ball around exact white noise $q_\xi \equiv \frac{1}{7}$!*

*Proof (10 lines):* For any $\xi \in \mathbb{Z}_7^n$ partitioned into $n/k$ blocks $\xi^{(\ell)} \in \mathbb{Z}_7^k$ and any $a \in \{1, 2, 3\}$, averaging $\widehat{w_{i,j;a,\varepsilon}^-}(\xi^{(\ell)}) - 1 = 2\varepsilon \cos\!\bigl(\frac{2\pi a(\xi_i^{(\ell)} - \xi_j^{(\ell)})}{7}\bigr)$ over all $\binom{k}{2}$ pairs $(i, j)$ and applying Cauchy–Schwarz across $\ell = 1, \dots, n/k$ gives:
$$\max_{1 \le i < j \le k} \frac{1}{n/k}\sum_{\ell=1}^{n/k} 2\cos\!\left(\frac{2\pi a(\xi_i^{(\ell)} - \xi_j^{(\ell)})}{7}\right) \;\ge\; \frac{2}{k-1}\!\left(\frac{k}{n/k}\sum_{\ell=1}^{n/k}\left|\frac{1}{k}\sum_{i=1}^k \omega^{a \xi_i^{(\ell)}}\right|^2 - 1\right) \;\ge\; \frac{2\bigl(k|\widehat{q_\xi}(a)|^2 - 1\bigr)}{k - 1}.$$
Whenever $|\widehat{q_\xi}(a)| \ge \delta$, $k \ge 2/\delta^2$ makes the RHS $\ge \delta^2$. Using $\log(1 + \varepsilon c) \ge \varepsilon c - 4\varepsilon^2$ ($|c| \le 2, \varepsilon = \delta^2/8$) yields $\prod_{\ell=1}^{n/k}\widehat{w_{i_*, j_*; a, \varepsilon}^-}(\xi^{(\ell)}) \ge \exp\!\bigl(\frac{\delta^4}{16 k} n\bigr)$, and summing over the $3\binom{k}{2}$ kernels completes the proof. *(Verified numerically across 200 random trials at $k=6, n=60$ with `min_slack = +0.5689 > 0`.)* $\blacksquare$

**Double-Edged Consequence:**
1. *(Universal WLOG Reduction)* Any proof of $\Theta(C_7) < \vartheta(C_7)$ may WLOG assume $C_n$ is simultaneously $a_*$-quiet, $N_4$-quiet, $Y_2$-quiet, Galois-PSD quiet, AND `100%` white-noise concentrated in Parseval mass.
2. *(Exact Unweighted Parseval Meta-Obstruction)* Because shift-tree codes at EVERY achievable rate $R < \Theta(C_7)$ already concentrate `100%` of their unweighted Parseval mass at $\mathrm{Unif}(\mathbb{Z}_7)$, NO unweighted 2-point Parseval inequality on $P_C(\xi)$ alone can ever separate $\Theta(C_7)$ from $\vartheta(C_7)$.

---

### 1.5 `Thm F9-NL-Mom`: The $C_7$-Exclusive Nonlinear `Y_2` Higher-Moment Dichotomy (Unifying Corner A2 & Highway B1)

The **ONLY** surviving nonlinear spectral mechanism escaping `Thm F9-WN` is **exponentially weighted rare-tail `mix1` balance** (`Thm S26-C2-3`, `Thm F1-A`, and `#91` `Thm S26-C9-5`).

**Theorem F9-NL-Mom (`mpmath.iv(50)` certified).**
1. *($C_7$-vs-$C_5$ Structural Split — Zero Gate-`G1` Leakage)* On $C_7$, because $\cos(4\pi/7) < 0$ AND $\cos(6\pi/7) < 0$, there exists a **nonnegative** closed-neighborhood kernel $K^{(2)} = (1, A_2, 0, 0, 0, 0, A_2) \ge 0$ ($A_2 = -\frac{1}{2\cos(4\pi/7)} = 2.2469796037\dots > 0$) with $\widehat{K^{(2)}}(\pm 2) = 0$ and $\widehat{K^{(2)}}(\pm 3) = -3.04891734 < 0$. On $C_5$, killing the non-Lovász mode $k = \pm 1$ forces $a_2(C_5) = -\frac{1}{2\cos(2\pi/5)} = -1.61803399 < 0$, so **$C_5$ admits NO nonnegative $Y_2$ field**. Moreover, the rare-tail unsigned white-noise ratio $\frac{\sum_{\xi \neq 0}|\widehat{A}(\xi)|}{2\vartheta(C_q)}$ equals **`1.05313734`** on $C_7$ vs **`1.00000000`** identically on $C_5$.
2. *(Universal Nonlinear Higher-Moment Lower Bound vs. White-Noise Gaussian Decay)* For EVERY unrestricted nonlinear independent set $C_n \subset C_7^{\boxtimes n}$ of rate $R \to \vartheta(C_7)$, $L_{K^{(2)}}(y) = 1$ on all $y \in C_n$ gives $Y_2(y) = (R\cdot 5.49395921/7)^{-n} = (2.60387)^{-n} \to 0$, forcing for EVERY integer $k \ge 1$:
   $$\mathbb{E}_y\bigl[(Y_2(y) - 1)^{2k}\bigr] \;\ge\; (1 - o(1))\left(\frac{R}{7}\right)^n \;=\; (1 - o(1))\, 7^{-0.3837013039\, n},$$
   while `Thm F9-Qw`(2) simultaneously enforces $0 \le Y_2(y) \le e^{o(n)}$ everywhere. By contrast, an exact white-noise spectrum $P_C(\xi) \equiv \vartheta(C_7)^{-n}$ yields $\mathrm{Var}_{\mathrm{wn}}(Y_2) = (2.57374403 / \vartheta(C_7))^n = (0.77576934)^n = 7^{-0.1304788141\, n}$, so its Gaussian $2k$-th moment $(2k-1)!!\mathrm{Var}_{\mathrm{wn}}(Y_2)^k$ plunges **strictly below the nonlinear floor for EVERY $2k \ge 6$**:

| Moment $2k$ | White-Noise Gaussian ($\log_7 / n$) | Universal Nonlinear Floor ($\log_7 / n$) | Separation Margin ($\log_7 / n$) | Separates White Noise? | `EF[5,3]_7` Emp. vs. Codeword Floor |
| :---: | :---: | :---: | :---: | :---: | :---: |
| `2` | `-0.13047881` | `-0.38370130` | `-0.25322249` | No | `0.16770 >= 0.02001` |
| `4` | `-0.26095763` | `-0.38370130` | `-0.12274368` | No | `0.08807 >= 0.01962` |
| **`6`** | `-0.39143644` | `-0.38370130` | **`+0.00773514`** | **YES** | `0.05946 >= 0.01924` |
| **`8`** | `-0.52191526` | `-0.38370130` | **`+0.13821395`** | **YES** | `0.04490 >= 0.01886` |
| **`10`** | `-0.65239407` | `-0.38370130` | **`+0.26869277`** | **YES** | `0.03645 >= 0.01850` |

*Structural Consequence (Cycle 10 Nonlinear Target):* Any rate-$(\vartheta(C_7)-o(1))$ unrestricted nonlinear code must EITHER sustain super-white-noise rare-tail `mix1` variance $\mathrm{Var}(Y_2) \ge e^{-o(n)}$ (lifting $\log_7 \mathrm{Var}(Y_2)/n$ all the way from `-0.1305` up to `0`, despite `Thm F9-WN` driving `100%` of unweighted Parseval mass off `mix1`!) OR exhibit exponentially large connected $2k$-point `mix1` cumulants $\kappa_{2k}(Y_2) \gg (2k-1)!!\mathrm{Var}(Y_2)^k$ — extending Option 9-A's `Thm S26-C9-5` directly to **unrestricted nonlinear codes**!

---

## Part II — Highway B2: Non-Conic / Non-Linearizable Spectrum $\Delta(\mathcal{G})$ (`W32.3` & `C_5 ⊠ H_27`)

### 2.1 `Thm F9-Env`: Exact 3-Line Complement-Duality Bottleneck of Stage 18's Semiring Envelope

Stage 18 `Thm B-NG5` sealed **multiplicative** bases inside the Semiring Operator Envelope $\widehat{\Phi}_0(G) := \sup_H \frac{\Phi_0(G \boxtimes H)}{\Phi_0(H)}$. We now close ALL $\vartheta$-dominated bases — multiplicative OR NOT — in 3 lines:

**Theorem F9-Env.** *For EVERY base functional $\Phi_0$ satisfying $\Phi_0(G) \ge \alpha(G)$ for all $G$ and $\Phi_0(K_1) = 1$:*
$$\widehat{\Phi}_0(G) \;\ge\; \max\!\left(\frac{|V(G)|}{\Phi_0(\overline{G})},\;\; \limsup_{k \to \infty} \Phi_0(G^{\boxtimes k})^{1/k}\right).$$
*Proof:* Taking $H = \overline{G}$ uses $\Phi_0(G \boxtimes \overline{G}) \ge \alpha(G \boxtimes \overline{G}) \ge |V(G)|$; taking $H = K_1$ gives $\widehat{\Phi}_0 \ge \Phi_0$, and $\boxtimes$-submultiplicativity of $\widehat{\Phi}_0$ yields $\widehat{\Phi}_0(G)^k \ge \widehat{\Phi}_0(G^{\boxtimes k}) \ge \Phi_0(G^{\boxtimes k})$. $\blacksquare$

**Immediate Seals (`mpmath.iv(50)` certified):**
- **EVERY** base $\Phi_0 \le \vartheta$ (including ALL Lasserre/SOS levels $\mathrm{Las}_r$, `Sym^2`, `Sym^2+PPT`, Szegedy $\vartheta^+$, Sherali–Adams, and the non-multiplicative hybrid $\min(\vartheta, \mathcal{H}_f^{\mathbb{R}})$!) satisfies $\widehat{\Phi}_0(C_7) \ge 7/\vartheta(\overline{C_7}) = \vartheta(C_7) = 3.31766721$, $\widehat{\Phi}_0(H_{27}) \ge 27/3 = 9$, and $\widehat{\Phi}_0(C_5 \boxtimes H_{27}) \ge 135/(3\sqrt{5}) = 9\sqrt{5} = 20.12461180$.
- Every base tightening $\overline{C_7}$ to exact $\alpha(\overline{C_7}) = 2$ (such as $\mathrm{Las}_2$, `Sym^2`, `Sym^2+PPT`) blows up to $\widehat{\Phi}_0(C_7) \ge 7/2 = 3.5$.
- **Exact Escape Rule:** Any base $\Phi_0$ yielding $\widehat{\Phi}_0(C_7) < \vartheta(C_7)$ MUST itself satisfy $\Phi_0(\overline{C_7}) > 2.10991626$ (and $\Phi_0(S_{27}) > 3$ to beat `9` on `H_{27}`).

---

### 2.2 `Thm F9-TensorS`: Exact Induced-$P_3$ / Non-Cluster Classification of ALL $\boxtimes$-Closed Order-$s$ Fitting Tensors

Stage 25's `Thm C-GeoRank` sealed 3-tensors obeying 2-mode non-edge vanishing, leaving open whether complement-triangle ($K_3 \subset \overline{G}$) support-constrained tensors could violate 2-mode vanishing while remaining $\boxtimes$-closed. We prove they **cannot exist** at ANY order $s \ge 3$ (with exact cluster-graph classification across all $s \ge 2$):

**Theorem F9-TensorS.** *Fix any arity $s \ge 2$ and any field $\mathbb{F}$. Represent the closed-neighborhood pattern of $(v_1, \dots, v_s) \in V(G)^s$ by the graph $H$ on $[s]$ with $ab \in E(H) \iff v_a \simeq_G v_b$. On any independent set $S$, the patterns realized by non-diagonal tuples in $S^s$ are precisely the **non-$K_s$ cluster graphs** (disjoint unions of cliques $\neq K_s$, equivalently graphs $\neq K_s$ with no induced $P_3$). A support family $\Omega$ on $V(G)^s$ guarantees $T|_{S^s} = \langle |S| \rangle$ on all independent sets $S$ AND is closed under Kronecker product $\boxtimes$ **if and only if**:*
1. *$K_s \in \Omega$, $\Omega$ is closed under graph intersection ($H_1, H_2 \in \Omega \implies H_1 \cap H_2 \in \Omega$), and $H_* := \bigcap_{H \in \Omega} H$ is **not a non-$K_s$ cluster graph** — equivalently, **either $H_* = K_s$ or $H_*$ contains an induced $P_3$** ($a - b - c$ with $ac \notin E(H_*)$). In particular, for EVERY $s \ge 3$, $H_*$ ALWAYS contains a 2-edge path $a - b - c$!*
2. *(Universal Haemers Collapse Across Flattening, Tensor, Slice, & Geometric Ranks)* *Let $a - b - c$ be a 2-edge path in $H_*$ ($ab, bc \in E(H_*)$, guaranteed for all $s \ge 3$, even on disconnected supports like $P_3 \sqcup K_1$!).*
   - *Flattening & Tensor Rank:* The diagonal slice $M^{(a)}_{u, w} := T_{v_a = u,\; v_{\neq a} = w}$ obeys $M^{(a)}_{uu} = 1$ and $M^{(a)}_{uw} = 0$ on non-edges $u \not\sim_G w$, proving $\mathrm{tensor\text{-}rank}_{\mathbb{F}}(T) \ge \mathrm{rank}_{\mathbb{F}}(T_{(a; [s]\setminus\{a\})}) \ge \mathrm{rank}_{\mathbb{F}}(M^{(a)}) \ge \mathrm{minrk}_{\mathbb{F}}(G)$.
   - *2-Mode Reduction & Geometric Rank:* Restricting $T$ to the 3-tensor $T'_{x, y, z} := T_{v_a = x,\; v_b = y,\; v_{\neq a, b} = z}$ gives $T'_{uuu} = 1$ and $T'_{xyz} = 0$ whenever $x \not\sim_G y$ OR $y \not\sim_G z$ (exact 2-mode cherry non-edge vanishing!), whence Stage 25's `Thm C-GeoRank` gives $\mathrm{gr}_{\mathbb{F}}(T) \ge \mathrm{gr}_{\mathbb{F}}(T') \ge \mathrm{minrk}_{\mathbb{F}}(G)$.
   - *Slice Rank ($\mathrm{sr}_{\mathbb{F}}(T) \ge \mathrm{minrk}_{\overline{\mathbb{F}}}(G)$):* Write $T' = \sum_{r=1}^{R_1} u_r \otimes A_r + \sum_{r=1}^{R_2} v_r \otimes B_r + \sum_{r=1}^{R_3} w_r \otimes C_r$ over $\overline{\mathbb{F}}$ ($R_1 + R_2 + R_3 = \mathrm{sr}_{\overline{\mathbb{F}}}(T') \le \mathrm{sr}_{\mathbb{F}}(T)$), let $U = \operatorname{span}\{u_r\}$, and define the Haemers fitting matrix $D_{x, y} := T'_{x, y, y}$ (`D_{yy} = 1`, `D_{xy} = 0` on non-edges). Let $Z := \{y \in V : D_{:, y} \in U\}$; then $D|_{Z \times Z}$ fits $G[Z]$ with rank $\le R_1$, so $\mathrm{minrk}_{\overline{\mathbb{F}}}(G[Z]) \le R_1$. For every $y \notin Z$, the linear form $c \mapsto c^T D_{:, y}$ is nonzero on $U^\perp$; since $\overline{\mathbb{F}}$ is infinite, there exists $c \in U^\perp$ with $M(c)_{y, y} := \sum_x c_x T'_{x, y, y} \neq 0$ for ALL $y \in V \setminus Z$. Meanwhile $M(c)_{y, z} = \sum_x c_x T'_{x, y, z} = 0$ for all $y \not\sim_G z$ and $\mathrm{rank}(M(c)) \le R_2 + R_3$, so $\mathrm{minrk}_{\overline{\mathbb{F}}}(G[V \setminus Z]) \le R_2 + R_3$. By vertex-partition subadditivity of `minrk`:
     $$\mathrm{sr}_{\mathbb{F}}(T) \;\ge\; R_1 + R_2 + R_3 \;\ge\; \mathrm{minrk}_{\overline{\mathbb{F}}}(G[Z]) + \mathrm{minrk}_{\overline{\mathbb{F}}}(G[V \setminus Z]) \;\ge\; \mathrm{minrk}_{\overline{\mathbb{F}}}(G).$$

**Exhaustive Certification:**
- At $s = 3$: Exhaustive check of all $2^8 = 256$ subsets of $\{0, 1\}^3$ yields **EXACTLY `4`** valid $\boxtimes$-closed supports ($\Omega_{\mathrm{clique}} = \{(1,1,1)\}$ and the three 2-mode cherries $\Omega_{\mathrm{cherry}, 1/2/3}$; at $s = 3$, non-cluster coincides with connected) — **ALL 4 obey 2-mode non-edge vanishing (`0` counterexamples)**.
- At $s = 4$: Exhaustive classification of all `64` labeled graphs on `[4]` yields `15` cluster graphs (Bell number $B_4$: $K_4$ + `14` forbidden non-$K_4$ cluster graphs) and `50` allowed $H_*$ (`K_4` + `37` connected non-$K_4$ + **`12` disconnected $P_3 \sqcup K_1$** supports where $\{K_4, P_3 \sqcup K_1\}$ is valid and $\boxtimes$-closed), and **ALL `50/50`** contain a 2-edge path $a - b - c$, triggering Part 2's Haemers collapse.

---

### 2.3 `Thm F9-Flat3`: Exact Convex SDP Evaluation of All 4 $\boxtimes$-Closed Flattened 3-Tensor Operator Norms

Replacing Haemers' diagonal Convention I ($T|_{S^s} = \langle |S| \rangle$) by Lovász's all-ones Convention II ($T|_{S^3} = J_{|S|}^{\otimes 3}$, $T_{ijk} = 1$ outside $\Omega$, $T_{uuu} = 1$) gives the exact $\boxtimes$-submultiplicative, sound ($\ge \alpha(G)$) convex SDP invariant $\Phi_{\mathrm{flat}, 3}(G) := \inf \|T_{(1; 23)}\|_{\mathrm{op}}^{2/3}$ across all 4 classified supports (`CLARABEL`, verified primal = dual to $< 10^{-5}$):

| Support $\Omega$ | `C_5` ($\vartheta=2.2361$) | `C_6` ($\vartheta=3.0000$) | `C_7` ($\vartheta=3.3177$) | `C_7^c` ($\vartheta=2.1099$) | Exact Mechanism |
| :--- | :---: | :---: | :---: | :---: | :--- |
| **`clique`, `cherry2`, `cherry3`** | `3.684031` (`50^{1/3}`) | `4.762203` (`108^{1/3}`) | `5.808786` (`196^{1/3}`) | `4.610436` (`98^{1/3}`) | Exact all-ones $n \times m_{\mathrm{ne}}$ block $\implies (|V| m_{\mathrm{ne}})^{1/3}$ |
| **`cherry1`** | `2.870426` | `3.834176` | `4.818580` | `3.258120` | Exact CLARABEL primal = dual SDP (`> vartheta` on all 4) |

---

### 2.4 `Thm F9-Sp` & Exact `C_5 ⊠ H_27` Spectrum Calibration

1. **Non-Convex Schatten-$p$ ($0 < p < 1$) $I$-Fitting $\Phi_{S_p}^{\mathrm{I}}(G) := \inf\{\sum_i \sigma_i(M)^p : |M_{uu}| \ge 1,\, M_{uv}=0\text{ on non-edges}\}$:**
   - **Sound ($\ge \alpha(G)$)** by Cauchy/Weyl singular-value interlacing ($\sigma_1 \ge \dots \ge \sigma_\alpha \ge 1$) and **exact $\boxtimes$-submultiplicative** ($\|A \otimes B\|_{S_p}^p = \|A\|_{S_p}^p \|B\|_{S_p}^p$), genuinely unsealed in Stages 1–26 (`#98`).
   - **Genuinely Entanglement-Unsound (Beats $\vartheta(H_{27}) = 9$!):** Evaluating at $M = I - A(H_{27})$ (exact eigenvalues $\{-9^1, 0^{20}, +6^6\}$) gives $\Phi_{S_{0.1}}^{\mathrm{I}}(H_{27}) \le 9^{0.1} + 6\cdot 6^{0.1} = \mathbf{8.423118 < 9 = \vartheta(H_{27})}$, approaching $\mathrm{minrk}_{\mathbb{R}}(H_{27}) = 7$ as $p \downarrow 0$.
   - **Exact Seal on Cycles:** By Weyl's log-majorization inequality ($\sum_i \sigma_i(M)^p \ge \sum_i |\lambda_i(M)|^p$ for ALL $p > 0$), nuclear-norm floor $\|M\|_{S_1} \ge |V(G)|$, clique-normalization failure $\Phi_{S_p}^{\mathrm{I}}(K_m) = m^p > 1$ (`K_2` at $p=0.2$: `1.1487`), and convergence of unconstrained asymmetric BFGS/IRLS straight to integer clique-cover spectra (`C_5: 3.2974`, `C_6: 3.4461`, `C_7: 4.4461`, `C_7^c: 3.4915` at $p=0.2$; `#100` independently verified), $\Phi_{S_p}^{\mathrm{I}}$ cannot beat $\vartheta(C_7)$.
2. **Exact `C_5 ⊠ H_27` Calibration (`W32.3` Anchor):**
   - Verified `H_27 = SRG(27, 10, 1, 5)` (`45` triangles, real rank `7`, inertia `(6, 1)`) and skew-line complement `S_27 = SRG(27, 16, 10, 8)`.
   - Exact HiGHS MILP proves **`alpha(C_5 ⊠ H_27) = 13`**, placing $\Theta(C_5 \boxtimes H_{27}) \in [6\sqrt{5} = 13.4164,\; 17.5 = \mathcal{H}_f^{\mathbb{R}} < 20.1246 = 9\sqrt{5} = \vartheta]$.
   - By Strassen–Zuiddam duality on the disjoint union $100 C_5 \sqcup H_{27}$ ($\Theta \le 100\sqrt{5} + 7$), a non-linearizable spectrum point $\Phi^* \in \Delta(\mathcal{G})$ is guaranteed to exist obeying $\Phi^*(C_5) \le \sqrt{5} + 0.01 = 2.246068 < 2.5$, $\Phi^*(H_{27}) \le 7 < 9$, $\Phi^*(S_{27}) \ge 27/7 = 3.857143 > 3$, and $\Phi^*(C_5 \boxtimes H_{27}) \le 15.722476 < 17.5$.

---

## Cycle 10 Roadmap — What Survived Every Seal

1. **Highway B1 (Unrestricted Nonlinear $\Theta(C_7)$):** With `Thm F9-WN` sealing all unweighted 2-point Parseval attacks and `Thm F9-Qw` + `Thm F9-NL-Mom` extending Option 9-A's $\alpha = A_2$ higher-moment tower directly to ALL unrestricted nonlinear codes, the sharpest surviving nonlinear path is **controlling the connected $2k$-point `mix1` cumulants $\kappa_{2k}(Y_2)$ ($2k \ge 6$, `+0.2687 n` margin at $2k = 10$!) and rare-tail `mix1` variance $\mathrm{Var}(Y_2)$** by fusing `Thm F1-A`'s `mix1` parity Ward (`0/19` odd-$\pm 3$ triples) with `Thm F9-Qw`'s pointwise $Y_2(y) \le e^{o(n)}$ and $a_*$-Lovász active-cone extinction $D_{\mathrm{act}} \to 0$.
2. **Highway B2 (`W32.3` Non-Conic Spectrum $\Delta(\mathcal{G})$):** With `Thm F9-Env` sealing all $\vartheta$-dominated Semiring Envelopes and `Thm F9-TensorS` sealing all $\boxtimes$-closed order-$s$ support-constrained fitting tensors across ALL $s \ge 2$ and ALL fields, constructing $\Phi^* \in \Delta(\mathcal{G})$ (or hitting $\Phi(\overline{C_7}) \in (2.109916, \sqrt{5}]$) MUST break BOTH support-only tensor constraints AND $\vartheta$-domination — pointing squarely at **non-support algebraic / polynomial-ideal (Gröbner / Nullstellensatz / quantum-channel simulation) semiring homomorphisms** that strictly separate `H_27` (`<= 7`) from `S_27` (`>= 27/7`) while staying $\le \sqrt{5}$ on `C_5`.

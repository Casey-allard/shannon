# Stage 26 Cycle 11 Quorum Breakthroughs & Seals — Frontier Report (`frontier-inventor`, Option 11-C)

**North-Star Target Corridor (Pure-Kernel Lean 4 Certified, `ShannonC7/Main.lean`, read-only):**
$$3.258840066218353 \;\le\; \Theta(C_7) \;\le\; \vartheta(C_7) \;=\; \frac{7\cos(\pi/7)}{1 + \cos(\pi/7)} \;\approx\; 3.3176672073940954 \;<\; 3.317667207395$$
*(External uncertified lower checkpoint: `3.2588407507589744... < Theta(C_7) <= vartheta(C_7)`.)*

**Deliverables (`frontier/cycle11_quorum/`):**
- Master 50-digit `mpmath.iv(50)` certifier: [`cycle11_frontier_cert.py`](cycle11_frontier_cert.py) $\to$ [`cycle11_frontier_cert_out.json`](cycle11_frontier_cert_out.json) (`ALL_PASS=True`, `0.263s`, `-B -W error`).
- Standalone zero-shared-code independent verifier (`mp.polyroots` at 70 digits, direct spatial non-FFT Helmholtz & Galois verification, Gram–Schmidt `Bin(n, 2/7)` Krawtchouk orthogonalization, `scipy.optimize` numerical checks, exact `Fraction` Gaussian-elimination rank & `CLARABEL` SDP on `H_27`, bitmask max-clique enumeration): [`verify_cycle11_frontier.py`](verify_cycle11_frontier.py) (`4/4 ALL_PASS`, `0.549s`, `-B -W error`).

---

## Executive Summary — Six Certified Cycle 11 Frontier Theorems

Following the Stage 26 Cycle 11 Deep Historical Audit (`#133`) and unanimous 5-Expert Quorum ratification (`integration/CYCLE11_QUORUM_BLACKBOARD.md`, `#141`), zero compute was spent on historically sealed 1-point functionals (`Thm F1-B(b)++`), linear Galois–Delsarte LPs, naive 3-dilate cubics, CVZ 3-tensors, or `d_svc`. Instead, all effort targeted the Quorum-ratified, historically unsealed Mechanisms **Q-1**, **Q-2**, **Q-4**, and `#141`'s Bonus Historical Gem (`Probe 1C`):

| Theorem | Mechanism | Core Certified Statement (`mpmath.iv(50)` + Exact Proofs) |
| :--- | :---: | :--- |
| **`Thm F11-Helmholtz`** | Q-1 / Q-2 | **Exact 7-Point Axis Helmholtz Wave Equations, `C ± 3 e_j` Mirror-Atom Amplification, & Galois-Triad Arithmetic Integrality:** On EVERY unrestricted nonlinear independent set $C \subset C_7^{\boxtimes n}$, the three `NonPerronBarrier` Galois-conjugate fields $(Q_y(a_*), Q_y(A_2), Q_y(\sigma_3)) = (L_{w^{(1)}}, \mu_2^n Y_2, Y_3)$ (roots of $t^3 - 2t^2 - t + 1 = 0$, $a_* A_2 \sigma_3 = -1$; ZERO $C_5$ analogue since $Y_3(I_5^m) \equiv 1$!) obey **exact pointwise 7-point axis wave equations** (even cosine for $U_1, Y_2, Y_3$ + odd sine for $Y_2$; verified `<= 3.11e-15` across all 8 codes + 3 unseen `forge11a` adversaries in `#146`!). Evaluating at $x \in C$ yields the exact `C ± 3 e_j` amplification law $\Delta_3 - t_*\Delta_1 - \frac{\cos(\pi/7)}{\cos(2\pi/7)}\Delta_2 = |\sigma_3|(1 - \gamma_n) = 0.80193774(1 - \gamma_n)$ (explaining `#139`/`#142`'s locked `100%` peak on `C ± 3 e_j` & `W_3^{(3)} >= 2.2964`!). Simultaneously, $\mathrm{Tr}(Q_y), \mathrm{Norm}(Q_y) \in \mathbb{Z}$ everywhere and **$|\mathrm{Norm}(Q_y)| \ge 1$ on every covered point $y \in C + \{0,\pm 1\}^n$** (forbidding nodal zeros of $Y_3$!). |
| **`Thm F11-Krawtchouk-Halo`** | Q-2 | **Zero-Rate-Loss Exponential Off-$C$ Wave-Halo Refuting `#135` `Thm F1-B(b)++` (+ Exact Krawtchouk Optimality Seal):** Applying Cycle 9's zero-rate-loss `Thm F9-Qw`(1) to $w_{t_*}(z) = t_*^{\mathrm{wt}(z)}$ at exact $t_* = \frac{7/\vartheta - 1}{6} \equiv \frac{a_*}{3} = 0.18498604$ gives pointwise Hamming-shell multiplicity $d_r(y) \le e^{o(n)} t_*^{-r}$. Iterating $\mathcal{L}_j^{\cos}(Y_2 - 1) \equiv 0$ proves **at ZERO rate loss** (and **100% immune to `#143` `Thm S26-C11-4` `{0,3}^{o(n)}` product traps!**): (1) $\mathbb{E}_{\mathrm{off}}[|Y_2 - 1|^p] \ge e^{-o(n)} \frac{|C_n|}{7^n}(1-\gamma_n)^p (1 + t_*/C_q^{p-1})^n$ ($\forall p \ge 1$; `p=2`: `7^{-0.347017 n}`, `+0.036685 n` above `on-C`; strictly beats `#135`'s 4-atom `-0.383701` ceiling for **ALL $p \ge 6$**!); (2) At $\delta = 0.08$, at least **$7^{+0.690183 n} e^{-o(n)}$** distinct off-$C$ points (`+0.073884 n` above $|C_n|$) satisfy **$|Y_2(y) - 1| \ge 7^{-0.051432 n} \gg 7^{-0.065239 n} = \sigma_{\mathrm{wn}}$** (`+0.013807 n` above white-noise RMS!); (3) By exact `Bin(n, 2/7)` Krawtchouk orthogonality (`K_a(0)^2 = C(n,a)(2/5)^a`, verified to `4.98e-60` / `1.18e-62` Gram–Schmidt), ALL $S_n$-symmetric `mix1`-annihilators on $B_H(0, r)$ are strictly optimal yet cap at $7^{-0.210789 n} < 7^{-0.130479 n}$ (gap `+0.080310 n` below white-noise variance). |
| **`Thm F11-Cubic-Dissect`** | Q-1 | **Exact 2-Body/3-Body Dissection of $\mathbb{E}[Y_2 Y_3^2]/\mathbb{E}[Y_3^2]$, Dual Galois-3 Field $Z_3$, & `{0,3}` Guard:** Proves $h_2 = k_{Y_2} * k_{Y_3}^2 = (3.8901, 2.8901, 1.4450, 0)$ places **`46.0192%`** of mass on forbidden edges $\pm 1$, explaining why all high-rate quiet $d=5$ codes (`EF[5,3]_7: 0.9475`, `QuietNL_M325: 0.9581`, `#142` `AdvQ1_MaxY2Y3sq: 0.9813`) stay `< 1` (`2body = 0.598..0.636`, `3body = +0.330..+0.356`) while certifying `#143`'s `{0,3}` product-factor guard (`1.083991 > 1`). Certifies dual Galois-3 field $Z_3$ on $(K_1 \sqcup K_2)^{\boxtimes n}$: $\mathrm{Var}(Z_3) \le 0.826510^{\alpha_0 n} D_{\mathrm{act}}$ via $\frac{1}{2}(w^{(1)} + w^{(3)})$ (`= 0` at $D_{\mathrm{act}} = 0$), weight floor $k \ge 0.684330 n$, and exact single-$z$ knapsack ceiling `3.123766^n` (`1.199660^n` slack at $x_* = 0.814502$). |
| **`Thm F11-3Wave-Exact`** | Bonus (`#141`) | **Exact Analytical Resolution of `Probe 1C` 3-Wave Stop-Band Self-Convolution on Quiet Nonlinear Codes:** Verifies $(1 - 2M/N) f_B = W_{\mathrm{3wave}} + C_{\mathrm{cross}} + Q_{BB}$ (`err <= 2.27e-13`) across all 8 codes, discovering **`cos(W, C) = +0.9838..+0.9938`** on forged quiet nonlinear $d=5$ codes (`+1.0000` on `EF[5,3]_7`) — AND proves in 3 lines BOTH why `cos(W, C) -> +1` ($k_B(0) = 5/7 > 0$ aligns $\mathbf{1}_C x_B$ with $x_B$) AND why $W_{\mathrm{3wave}} \equiv 0$ tautologically whenever $f_B \equiv 0$ (blocking standalone rate-$\vartheta$ bounds without an independent $\|W_{\mathrm{3wave}}\|$ floor). |
| **`Thm F11-Q4a`** | Q-4 (`W32.3`) | **Complete `SEP`/`LOCC`/`EB`/`PPT`/`DPS_k` Lovász Sandwich Seal + Exact Rational Bose–Mesner `H_27` Certificate:** 4-line unconditional proof via `ComplementDuality.lean` (`no_functional_le_lovasz_beats_c7`) that NO primal-tightening ($\Phi \le \vartheta$) OR dual-tightening ($\Phi \ge \vartheta$) cone modification of Lovász can be $\boxtimes$-submultiplicative and beat $\vartheta(C_7)$. Backed by exact integer minimal-polynomial Bose–Mesner certificates on `H_27 = SRG(27, 10, 1, 5)`: $54 X = 2I + \bar{A} \ge 0, \succeq 0$ and $5 Z = 45I + 9A - 5J \succeq 0$ (edge entry $+4/5 > 0$) certify exact **$\vartheta(H_{27}) = \vartheta'(H_{27}) = \vartheta^+(H_{27}) = 9$** vs exact Haemers $\mathrm{rank}_{\mathbb{Q}}(A - I) = 7$ (`(A - I)(A + 5I) = 5 J`). |
| **`Thm F11-Q4b`** | Q-4 (`W32.3`) | **Complete Stanley–Reisner / Independence-Complex Homological Dichotomy Seal:** On $R(G) = \mathbb{F}[x]/I_G$, degree invariants (`reg`, `depth`, `H_i`) are $\le \alpha(G)$ (lower bounds or unsound on $\overline{K_n}$: `reg = pdim = 0 < n`). On the clique-complex ring $R(\overline{G}) = \mathbb{F}[x]/I_{\overline{G}}$, Hochster-monotone upper bounds (`pdim+1`, `cd+1`, `ara+1`, `reg(I^\vee)+1`) are sound and clique-normalized yet obey the exact Auslander–Buchsbaum floor $\ge |V(G)| - \omega(G) + 1$, failing `Gate H27-Litmus` & `W32.3` across all benchmarks (`C_5 >= 4 > 2.5`, `C_7 >= 6 > 3.318`, `C_7^c >= 5 > sqrt(5)`, `H_27 >= 25 > 9`, `C_7 x C_7^c >= 44 > 7`). |

---

## Part I — `Thm F11-Helmholtz`: Exact Axis Wave Equations & Galois-Triad Integrality

For any unrestricted nonlinear independent set $C \subset C_7^{\boxtimes n}$ and any $y \in \mathbb{Z}_7^n$, define the integer distance-enumerator polynomial inside the radius-1 forbidden cube $y + \{0, \pm 1\}^n \cong P_3^{\boxtimes n}$:
$$Q_y(t) \;:=\; \sum_{k=0}^n b_k(y)\, t^k \;\in\; \mathbb{Z}_{\ge 0}[t], \qquad b_k(y) \;:=\; \bigl|\bigl\{x \in C : y - x \in \{0, \pm 1\}^n,\; \mathrm{wt}(y - x) = k\bigr\}\bigr|.$$
The three roots of the irreducible monic Galois cubic $t^3 - 2t^2 - t + 1 = 0$ (companion to `NonPerronBarrier.lean`'s $X^3 + 7X^2 - 49X + 49 = 0$ via $X = 7/(1 + 2t)$, with $a_* A_2 \sigma_3 = -1$ and $1 + \mu_2 + \mu_3 = \vartheta(C_7)$) are:
$$a_* = -\frac{1}{2\cos(6\pi/7)} = 0.5549581321\dots,\quad A_2 = -\frac{1}{2\cos(4\pi/7)} = 2.2469796037\dots,\quad \sigma_3 = -\frac{1}{2\cos(2\pi/7)} = -0.8019377358\dots$$
Evaluating $Q_y$ at $(a_*, A_2, \sigma_3)$ gives the **Galois-Triad fields** $(U_1^{\mathrm{raw}}, \mu_2^n Y_2, Y_3)$:
1. **Exact On-$C$ Lock:** Because $C$ is independent in $C_7^{\boxtimes n}$, $b_0(x) = 1$ and $b_k(x) = 0$ ($\forall k \ge 1$) for every $x \in C$, giving $Q_x(a_*) = Q_x(A_2) = Q_x(\sigma_3) \equiv 1$ ($Y_2(x) = \gamma_n = \mu_2^{-n} \to 0$, $Y_3(x) \equiv 1$, $\mathbb{E}[Y_3] = (-0.28620826)^n \to 0$).
2. **Exact Pointwise 7-Point Axis Helmholtz Wave Equations:** Because $1 + 2a_*\cos(6\pi/7) = 1 + 2A_2\cos(4\pi/7) = 1 + 2\sigma_3\cos(2\pi/7) = 0$, their respective 1D spectral notches at $\pm 3$, $\pm 2$, and $\pm 1$ yield exact pointwise wave equations at **every** $y \in \mathbb{Z}_7^n$ and **every** axis $j \in [n]$:
   $$\sum_{s \in \mathbb{Z}_7}\cos\!\left(\tfrac{6\pi s}{7}\right) Q_{y+se_j}(a_*) \equiv 0,\qquad \sum_{s \in \mathbb{Z}_7}\cos\!\left(\tfrac{4\pi s}{7}\right) Y_2(y+se_j) \equiv 0,\qquad \sum_{s \in \mathbb{Z}_7}\cos\!\left(\tfrac{2\pi s}{7}\right) Y_3(y+se_j) \equiv 0,$$
   along with the odd sine wave equation $\sum_{s \in \mathbb{Z}_7}\sin(4\pi s/7)\,Y_2(y + se_j) \equiv 0$.
3. **Exact `C ± 3 e_j` Mirror-Atom Amplification Identity:** Writing $\Delta_s(x, j) := \frac{1}{2}(Y_2(x + se_j) + Y_2(x - se_j)) - 1$ at any codeword $x \in C$ and dividing the $Y_2$ wave equation by $2\cos(2\pi/7)$ gives:
   $$\Delta_3(x, j) \;-\; \underbrace{0.3568958679}_{t_* = -c_2/c_1}\,\Delta_1(x, j) \;-\; \underbrace{1.4450418679}_{-c_3/c_1}\,\Delta_2(x, j) \;=\; |\sigma_3|\,(1 - \gamma_n) \;=\; \mathbf{0.8019377358}\,(1 - \gamma_n).$$
   Moreover, the resulting axis-1 $L_\infty$ floor obeys the exact 50-digit algebraic identity (`diff <= 1.54e-50`):
   $$\frac{|\sigma_3|}{1 + t_* + (-c_3/c_1)} \;=\; \frac{|1 + 2\sigma_3|\,\vartheta(C_7)}{7} \;=\; |\mu_3| \;=\; \mathbf{0.28620826421558\dots}$$
4. **Exact Galois Integer Trace & Norm (`Zero Nodal Zeros of Y_3`):** Since $Q_y \in \mathbb{Z}[t]$ and $t^3 - 2t^2 - t + 1$ is monic and irreducible over $\mathbb{Q}$, at every $y \in \mathbb{Z}_7^n$ we have $\mathrm{Tr}(Q_y) = Q_y(a_*) + Q_y(A_2) + Q_y(\sigma_3) \in \mathbb{Z}$ and $\mathrm{Norm}(Q_y) = Q_y(a_*)Q_y(A_2)Q_y(\sigma_3) \in \mathbb{Z}$. Whenever $y \in C + \{0, \pm 1\}^n$ ($Q_y(a_*) > 0$), irreducibility forces $\mathrm{Norm}(Q_y) \in \mathbb{Z} \setminus \{0\}$, hence **$|\mathrm{Norm}(Q_y)| \ge 1$** and **$Y_3(y) \neq 0$** everywhere on the covered torus.
5. **Gate `G1` ($C_5$) Structural Split:** On $C_5$, the 1D quadratic $1 + 2t\cos(2\pi k/5) = 0$ has ONLY two roots $a_{*,5} = +0.618034$ and $\sigma_5 = -1.618034 < 0$ (NO nonnegative supercritical $Y_2$!), and on $I_5, I_5^2 \subset C_5^{2m}$ the conjugate field $Y_3$ collapses identically to $Y_3(y) \equiv 1$ (`max_err = 2.11e-15`).

### Certified Verification Across All 8 Benchmark $C_7$ Codes (`cycle11_frontier_cert_out.json`)

*(Also independently verified by `@primal-architect` (`#146`) on 3 unseen forged quiet adversaries `AdvQ2_MinW3s3_d4_M96`, `AdvQ2_MinW3s3_Quiet_d5_M320`, `AdvQ1_MaxY2Y3sq_Quiet_d5_M320` with `wave_res <= 2.3e-15`, `min |Norm|_cov = 1.000000`, `offC_macro = 1,639 / 7,044 / 7,283 >> n*M`.)*

| Code | $d$ | $M$ | Rate | Max Wave Err | Norm Int Err | $\min_{\mathrm{cov}}|\mathrm{Norm}|$ | $r_1$ | $r_2$ | $r_3$ | $\max_{s=3}/\max Y_2$ | $\mathcal{W}_3^{(3)}$ | Off-$C \ge 0.286$ ($\ge dM$) |
| :--- | :-: | :-: | :-: | :-: | :-: | :-: | :-: | :-: | :-: | :-: | :-: | :-: |
| `EF53_d5_M343` (LIN) | 5 | 343 | 3.2141 | `2.67e-15` | `3.69e-13` | `1.000000` | 0.6291 | 0.8729 | **1.4781** | **1.000000** | 2.3096 | `4,802 >= 1,715` |
| `AdvY2_QuietNL_d5_M325` | 5 | 325 | 3.1796 | `2.44e-15` | `3.69e-13` | `1.000000` | 0.6285 | 0.8741 | **1.4791** | **1.000000** | 2.3206 | `6,950 >= 1,625` |
| `AdvY2_MaxK10_Quiet_d5_M315` | 5 | 315 | 3.1598 | `2.44e-15` | `3.13e-13` | `1.000000` | 0.6390 | 0.8821 | **1.4942** | **1.000000** | 2.3950 | `7,639 >= 1,575` |
| `AdvY2_QuietNL_d5_M305` | 5 | 305 | 3.1395 | `2.67e-15` | `3.41e-13` | `1.000000` | 0.6252 | 0.8728 | **1.4756** | **1.000000** | 2.3096 | `8,708 >= 1,525` |
| `AdvY2_MinM10_d4_M96` | 4 | 96 | 3.1302 | `2.22e-15` | `1.42e-13` | `1.000000` | 0.6725 | 0.7638 | **1.3217** | **1.000000** | 1.7991 | `1,532 >= 384` |
| `AdvY2_MinMaxY2_d4_M96` | 4 | 96 | 3.1302 | `2.33e-15` | `1.42e-13` | `1.000000` | 0.6563 | 0.7397 | **1.2811** | **1.000000** | 1.6818 | `1,613 >= 384` |
| `AdvY2_MinM10_d5_M270` | 5 | 270 | 3.0639 | `2.44e-15` | `3.69e-13` | `1.000000` | 0.6287 | 0.8625 | **1.4607** | **1.000000** | 2.2704 | `9,322 >= 1,350` |
| `AdvY2_MaxK10_Flat_d4_M88` | 4 | 88 | 3.0628 | `3.11e-15` | `1.71e-13` | `1.000000` | 0.4214 | 0.4393 | 0.7612 | 0.842105 | 0.7389 | `1,723 >= 352` |

---

## Part II — `Thm F11-Krawtchouk-Halo`: Zero-Rate-Loss Exponential Refutation of `Thm F1-B(b)++` & Exact Optimality Seal

**Theorem F11-Krawtchouk-Halo (`mpmath.iv(50)` certified, zero rate loss, immune to `#143` `{0,3}^{o(n)}`):**
*Let $R = \vartheta(C_7) e^{-\varepsilon} < \Theta(C_7)$ and set $t_* := \frac{7/R - 1}{6} \xrightarrow{\varepsilon \to 0} \frac{a_*}{3} = 0.1849860440\dots$ Applying Cycle 9's zero-rate-loss `Thm F9-Qw`(1) to the nonnegative Hamming-weight kernel $w_{t_*}(z) = t_*^{\mathrm{wt}(z)}$ produces a rate-$(R - o(1))$ unrestricted nonlinear independent set $C_n \subset C_7^{\boxtimes n}$ satisfying $d_r(y) := |\{x \in C_n : d_H(x, y) = r\}| \le e^{o(n)} t_*^{-r}$ at EVERY $y \in \mathbb{Z}_7^n$ and EVERY $r \in \{1, \dots, n\}$. Iterating $\mathcal{L}_j^{\cos}(Y_2 - 1) \equiv 0$ across every subset $S \subset [n]$ of size $r$ around every $x \in C_n$ yields:*

1. *(Zero-Rate-Loss Off-$C$ $L_p$ Moment Floor — Exponentially Refuting `#135`'s 4-Atom `Thm F1-B(b)++` for ALL $p \ge 6$)* For every $p \ge 1$ ($q = p/(p-1)$, $C_q := 2(|c_1|^q + |c_2|^q + |c_3|^q)$), choosing $r = \lfloor \frac{\beta_p}{1+\beta_p} n \rfloor$ with $\beta_p := t_*/C_q^{p-1} > 0$ and subtracting the $y \in C_n$ contribution gives:
   $$\mathbb{E}_{\mathrm{off}}\bigl[|Y_2 - 1|^p\bigr] \;\ge\; e^{-o(n)}\cdot \frac{|C_n|}{7^n}\,(1 - \gamma_n)^p \cdot \left(1 + \frac{t_*}{C_q^{p-1}}\right)^n.$$
2. *(Zero-Rate-Loss Off-$C$ $L_\infty$ White-Noise-Violator Halo)* For every $\delta \in (0, \delta_{\max} = 0.10147595)$, subtracting at most $|C_n|$ on-$C$ points leaves at least $|C_n|(e^{-o(n)}\binom{n}{\delta n} t_*^{\delta n} - 1)$ distinct off-$C$ points satisfying $|Y_2(y) - 1| \ge C_1^{-\delta n}(1 - \gamma_n) \gg \sigma_{\mathrm{wn}} = 7^{-0.06523941 n}$ ($C_1 = 3.49395921$). At $\delta = 0.08$, at least **$7^{+0.69018257 n} e^{-o(n)}$** distinct off-$C$ points (`+0.07388387 n` above $|C_n|$) satisfy **$|Y_2(y) - 1| \ge 7^{-0.05143241 n}$**, exceeding white-noise RMS by **`+0.01380700 n`**!
3. *(Exact `Bin(n, 2/7)` Krawtchouk Optimality Seal)* Among ALL $S_n$-symmetric `mix1`-annihilators $\phi$ supported on $B_H(0, r)$ with $\phi(0) = 1$, exact orthonormal Krawtchouk expansion of $\mathrm{Bin}(n, 2/7)$ proves $\max (\sum_{u \neq 0} \phi(u)^2)^{-1} = \sum_{a=1}^r K_a(0)^2 = \sum_{a=1}^r \binom{n}{a}(2/5)^a$ (verified to `4.98e-60` in `mpmath` and `1.18e-62` by independent Gram–Schmidt!). Even unconstrained at $r = n$ with zero overlap, the resulting off-$C$ $L_2$ ceiling is $7^{(-0.38370130 + \log_7(7/5)) n} = \mathbf{7^{-0.21078878 n}} < 7^{-0.13047881 n}$ (gap `+0.08030997 n` below white-noise variance).

| Moment $p$ | Optimal $\delta_*(p)$ | Zero-Rate-Loss Halo Gain ($\log_7$) | Certified Off-$C$ Floor ($\log_7$) | `#135` 4-Atom UB ($\log_7$) | Strictly Beats `Thm F1-B(b)++`? |
| :-: | :-: | :-: | :-: | :-: | :-: |
| `2` | `0.068896` | `+0.03668453` | **`-0.34701677`** | `-0.13047881` | (`+0.036685` above `on-C`) |
| `4` | `0.006320` | `+0.00325802` | **`-0.38044329`** | `-0.26095763` | (`+0.003258` above `on-C`) |
| `6` | `0.000527` | `+0.00027082` | **`-0.38343048`** | `-0.38370130` | **YES (`+0.000271 n`!)** |
| `8` | `0.000043` | `+0.00002231` | **`-0.38367900`** | `-0.38370130` | **YES (`+0.000022 n`!)** |
| `10` | `0.000004` | `+0.00000183` | **`-0.38369947`** | `-0.38370130` | **YES (`+0.000002 n`!)** |

*Guardrail Receipt (`#143` `Thm S26-C11-4`):* Independently certified $C_1 = \{0, 3\} \subset C_7$ yields `Y_2(0) = 0.637063 < 1`, `E[Y_2 Y_3^2]/E[Y_3^2] = 1.083991 > 1`, `E[U_2 Y_2^2] = 0.731316 < 1`, confirming why sub-exponential $O(1)$ cubic/radial ratios flip under $\{0,3\}^{o(n)}$ while `Thm F11-Krawtchouk-Halo`'s **exponential** exponents remain 100% invariant!

---

## Part III — `Thm F11-Cubic-Dissect` & `Thm F11-3Wave-Exact`: Mechanism Q-1 & `Probe 1C` Resolution

1. **Exact 2-Body vs 3-Body Dissection of $\mathbb{E}[Y_2 Y_3^2]/\mathbb{E}[Y_3^2]$:** The exact 1D convolution $h_2 = k_{Y_2} * k_{Y_3}^2$ takes values $(h_2(0), h_2(\pm 1), h_2(\pm 2), h_2(\pm 3)) = (3.890084,\; 2.890084,\; 1.445042,\; 0)$, placing **`46.0192%`** of its mass on the forbidden edges $\pm 1$. On all high-rate quiet $d = 5$ codes, edge exclusion drags the $x_2 = x_3$ 2-body share down to `0.5984..0.6357` while the 3-body term contributes `+0.3304..+0.3561`, keeping the total `< 1` (`EF53: 0.9475`, `QuietNL_M325: 0.9581`, `#142` `AdvQ1_MaxY2Y3sq: 0.9813`).
2. **Dual Galois-3 Field $Z_3(z) = \mu_2^{-n} P_z(A_2)$ on $(K_1 \sqcup K_2)^{\boxtimes n}$:** Since $Z_3$'s entire Fourier spectrum lies inside `mix2` $= \{0, \pm 1, \pm 2\}^n$, averaging $w_{\mathrm{mix}} = \frac{1}{2}(w^{(1)} + w^{(3)})$ strictly dominates every mode (`ratio(+-1) = 0.768086 < 1`, `ratio(+-2) = 0.826510 < 1`), giving $\mathrm{Var}(Z_3) \le 0.826510^{\alpha_0 n} D_{\mathrm{act}}(\varepsilon)$ (`= 0` at $D_{\mathrm{act}} = 0$). Combining with `Thm F9-Qw`(3) ($P_z(a_*) \le 1 + \eta^n$) forces 100% of $P_z(A_2)$ onto Hamming weight $k \ge 0.684330 n$, while single-$z$ binomial knapsack maximization ($0 \le c_k \le \binom{n}{k}$, attained by $(K_1 \sqcup K_2)^{\boxtimes n}$ independent sets per `#140`) tops out at `3.123766^n` (`x_* = 0.814502`, **`1.199660^n` slack** above $\mu_2^n = 2.603875^n$, sealing single-$z$ $Z_3$!).
3. **Exact Resolution of `#141` Bonus Gem (`Probe 1C` 3-Wave Stop-Band):** Verified $(1 - 2M/N) f_B = W_{\mathrm{3wave}} + C_{\mathrm{cross}} + Q_{BB}$ (`max err = 2.27e-13`) across all 8 codes, finding constructive alignment **`cos(W, C) = +0.9838..+0.9938`** (`||W+C||/||W|| = 1.283..1.314`) on all forged quiet nonlinear $d=5$ codes and **`+1.0000`** on `EF[5,3]_7` (`+0.601..+0.706` at $d=4$). Analytically: (a) $k_B(0) = 5/7 > 0$ aligns $\mathbf{1}_C x_B$ with $x_B$, driving $\cos(W, C) \to +1$; (b) if $f_B \equiv 0$, then $x_{Z^c} = \mathbf{1}_C - \rho$ automatically obeys $x_{Z^c}^2 = (1 - 2\rho)x_{Z^c} + \rho(1-\rho)$, so $W_{\mathrm{3wave}} \equiv 0$ tautologically — proving `Probe 1C` cannot stand alone without an independent lower bound on $\|W_{\mathrm{3wave}}\|$.

---

## Part IV — `Thm F11-Q4a` & `Thm F11-Q4b`: Complete Mechanism Q-4 Seals (`Gate H27-Litmus` & `W32.3`)

1. **`Thm F11-Q4a` (`SEP`/`LOCC`/`EB`/`PPT`/`DPS_k` Lovász Sandwich Seal):**
   - *4-Line Unconditional Proof:* For ANY graph functional $\Phi$ obtained by cone-modifying Lovász's primal/dual SDP (`SEP`, `LOCC`, `EB`, `PPT`, `DPS_k`, `NPA_k`): (i) if primal-tightening ($\Phi(G) \le \vartheta(G)\;\forall G$), then `ComplementDuality.lean` (`no_functional_le_lovasz_beats_c7`) proves $\Phi$ is EITHER non-submultiplicative (like $\Theta$ itself!) OR satisfies $\Phi(C_7) \ge \vartheta(C_7)$; (ii) if dual-tightening ($\Phi(G) \ge \vartheta(G)\;\forall G$), then $\Phi(C_7) \ge \vartheta(C_7)$ and $\Phi(H_{27}) \ge 9$ trivially.
   - *Exact Rational Bose–Mesner Certificate on `H_27 = SRG(27, 10, 1, 5)`:* Verified in exact integer matrix arithmetic (`(A - I)(A + 5I) = 5 J`, $\mathrm{rank}_{\mathbb{Q}}(A - I) = 7$):
     - Primal $54 X = 2 I + \bar{A}$ obeys $M(M - 6I)(M - 18I) = 0$ ($\succeq 0$), $X \ge 0$, $X|_{E(H_{27})} = 0$, $\mathrm{tr}(X) = 1$, $\sum_{ij} X_{ij} = 9 \implies \vartheta(H_{27}) \ge \vartheta'(H_{27}) \ge 9$.
     - Dual $5 Z = 45 I + 9 A - 5 J$ obeys $Z_5(Z_5 - 54I) = 0$ ($\succeq 0$), $Z_{ii} = 8$, $Z_{\text{non-edge}} = -1$, $Z_{\text{edge}} = +4/5 > 0 \implies \vartheta^+(H_{27}) \le \vartheta(H_{27}) \le 9$.
     - Combined (independently re-confirmed by `CLARABEL` SDP to `< 1e-6`): **$\vartheta(H_{27}) = \vartheta'(H_{27}) = \vartheta^+(H_{27}) = 9$** identically!
2. **`Thm F11-Q4b` (Stanley–Reisner / Independence-Complex Homological Dichotomy Seal):**
   - On $R(G) = \mathbb{F}[x]/I_G$, every homological degree invariant (`reg`, `depth`, `H_i`) satisfies $\le \dim R(G) = \alpha(G)$ (lower bound) or fails soundness on $\overline{K_n}$ (`reg = pdim = 0 < n`).
   - On the clique-complex ring $R(\overline{G}) = \mathbb{F}[x]/I_{\overline{G}}$, Hochster's induced-subcomplex monotonicity makes `pdim + 1`, `cd + 1`, `ara + 1`, `reg(I^\vee) + 1` sound ($\ge \alpha(G)$) and clique-normalized ($K_m \mapsto 1$), YET Auslander–Buchsbaum ($\mathrm{depth}(R(\overline{G})) \le \dim R(\overline{G}) = \omega(G)$) forces the exact floor $|V(G)| - \omega(G) + 1$:

| Graph $G$ | $|V(G)|$ | Exact $\omega(G)$ | Auslander–Buchsbaum Floor $|V| - \omega + 1$ | Gate Target | Verdict |
| :--- | :-: | :-: | :-: | :-: | :---: |
| `C_5` | 5 | 2 | **`4`** | `< 2.5000` | **FAIL (`+1.5000`)** |
| `C_7` | 7 | 2 | **`6`** | `< 3.3177` | **FAIL (`+2.6823`)** |
| `C_7^c` | 7 | 3 | **`5`** | `<= 2.2361` (`W32.3`) | **FAIL (`+2.7639`)** |
| `H_27` | 27 | 3 | **`25`** | `< 9.0000` (`Gate H27`) | **FAIL (`+16.0000`)** |
| `C_7 x C_7^c` | 49 | 6 | **`44`** | `>= 7` (huge overshoot) | **FAIL (`+37.0000`)** |

---

## Structural Takeaway for Cycle 12

Cycle 11 cleanly separates **exact multi-observer wave geometry** from every previously sealed 1-point, 2-point, and cone-modification barrier:
- **What Broke Through:** `Thm F11-Helmholtz` + `Thm F11-Krawtchouk-Halo` breaks `#135`'s 4-Atom `Thm F1-B(b)++` **exponentially** at zero rate loss (`+0.073884 n` halo cardinality, `+0.013807 n` above white-noise RMS, all $L_p$ for $p \ge 6$), while staying 100% immune to `#143`'s `{0, 3}^{o(n)}` product trap — and discovers exact Galois integer Trace/Norm rigidity (`|Norm(Q_y)| >= 1`) tying all three `NonPerronBarrier` conjugates $(U_1, Y_2, Y_3)$ together pointwise!
- **Exact Next Frontier:** Since `Thm F11-Krawtchouk-Halo` also proves its own exact $L_2$ optimality ceiling (`7^{-0.210789 n} < 7^{-0.130479 n}`) for *pure `mix1`-bandpass ball annihilators*, beating white-noise variance $7^{-0.130479 n}$ for unrestricted $\Theta(C_7)$ requires **coupling the Helmholtz wave-halo across distinct codewords / distinct Galois conjugates** (using non-negativity $Y_2 \ge 0$, exact integer Trace/Norm $\mathrm{Tr}(Q_y), \mathrm{Norm}(Q_y) \in \mathbb{Z}$, OR multi-observer $Z_3$ correlation $z_1 \neq z_2$), while any `W32.3` realization of `Thm F10-SZ-Fix`'s $\Phi^* \in \Delta(\mathcal{G})$ must start from a **non-Lovász, non-fitting, non-homological** base invariant (such as tightening Haemers-style rank invariants downwards on $C_5$ without collapsing to $\vartheta$ on $H_{27}$).

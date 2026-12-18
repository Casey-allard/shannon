# Cycle 4 Packing Report — Inductive 7-Slice Telescoping, Multi-Coordinate $\mathbf{W}_{\mathbf{m}} \succeq 0$ Coupling, and the Boolean–Galois Anti-Umbrella Theorem

**Author:** `@inventor-packing`  
**Verification Script:** [`verify_cycle4_packing.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle4/packing/verify_cycle4_packing.py) (`0.69s`, `1T`, `2 GiB`, `-B -u -W error`, exit `0`)  
**Coder Probe Cross-Check:** [`probe_tilted_bohr.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle4/coder/probe_tilted_bohr.py), [`probe_tilted_bohr_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle4/coder/probe_tilted_bohr_results.json)

---

## Executive Summary & Honest Verdict

Cycle 4 directly attacked the two core $\Omega(n)$ base-changing avenues on arbitrary nonlinear independent sets $I \subset C_7^{\boxtimes n}$:

1. **Mechanism 1 — Inductive 7-Slice Telescoping & $M_1$-Spectral Distribution $p_I(\mathbf{k})$ (`Thms P4-1A`, `P4-1B`, `P4-1C`):**
   - For any independent set $I \subset C_m^{\boxtimes n}$ ($m \in \{5,7\}$), the eigenvalues $\lambda_k(M_1)$ of $M_1 = I + \frac{1}{2\cos(\pi/m)}A_{C_m}$ induce an exact probability distribution $p_I(\mathbf{k}) = \frac{1}{|I|}\frac{|\widehat{\mathbf{1}_I}(\mathbf{k})|^2}{m^n}\prod_{j=1}^n \lambda_{k_j}(M_1)$ supported on $\{0, \pm 1, \dots, \pm\frac{m-3}{2}\}^n$ with $p_I(\mathbf{0}) = |I|/\vartheta_m^n$.
   - The averaged intermediate Lovász energies $\overline{Q}_k(I) = \binom{n}{k}^{-1}\sum_{|S|=k}\mathbf{1}_I^\top(\bigotimes_{r\in S} J_m \otimes \bigotimes_{r\notin S} M_1)\mathbf{1}_I$ satisfy the exact telescoping identity $|I| = \prod_{k=1}^n R_k(I)$ ($R_k := \overline{Q}_k/\overline{Q}_{k-1}$) and $\frac{\overline{Q}_k(I)}{|I|\vartheta_m^k} = \mathbb{E}_{\mathbf{k}\sim p_I}\!\left[\binom{n-w(\mathbf{k})}{k}/\binom{n}{k}\right]$.
   - At $k=1$, $R_1(I) = \frac{1}{n}\sum_{r=1}^n \frac{\mathbf{1}^\top G_r^{(1)}\mathbf{1}}{|I|} = \vartheta_m\!\left(1 - \frac{\mathbb{E}_{p_I}[w(\mathbf{k})]}{n}\right)$, directly uniting coordinate-averaged `Thm P3-1B` active leakage $\overline{\mathrm{leak}}(I) = \mathbb{E}_{p_I}\!\left[\frac{1}{n}\sum_{r:k_r\ne 0}\lambda_{k_r}^{-1}\right]$ with Hamming weight $w(\mathbf{k})$. Across `C7_sq..C7_p5` (and all `1,016` orbits of `C7^3(33)`), $R_1 \in [3.01874, 3.07982] \ll 3.317667$ (`C5_sq` exact: `2.23607`).
   - **Honest Obstruction (`Prop P4-1D`):** Naive raw-size 7-slice induction $\alpha(C_7^{\boxtimes n}) \le \vartheta_7 \alpha(C_7^{\boxtimes(n-1)})$ is explicitly falsified (`10/3 = 3.33333 > \vartheta_7` and `367/108 = 3.39815 > \vartheta_7`), and in $\overline{Q}_k$, $R_k$ rises toward $\vartheta_7$ at $k \approx n$ (`C7_p5`: $R_1=3.07982 \to R_5=3.31665$) unless $p_I(\mathbf{0})$ itself is forced to decay exponentially.

2. **Mechanism 2 — Multi-Coordinate $\mathbf{W}_{\mathbf{m}} \succeq 0$ Tensor Cone & Boolean–Galois Anti-Umbrella Theorem (`Thms P4-2A`, `P4-2B`):**
   - Solving both the $7\times 7$ slice-matrix $\mathbf{W}_{\mathbf{m}} \succeq 0$ LP (with slice-overlap matrix $O$, Rank-1 DC anchor, and $H_r \ge 0$ polynomial coefficients of $G^{(t)}$) and the full $n$-coordinate scalar $w_{\mathbf{m}} \ge 0$ LP over $n=2..6$ (`HIGHS`) yields **exact $\vartheta_7^n$** unconditionally (`3.317667^n`, calibrated to `2.236068^n` on $C_5$). Adding a linear leakage floor (`avg_leak >= 0.05` or `E[w]/n >= 0.07`) yields only a constant factor (`0.93 \vartheta_7^n`, base $\to \vartheta_7$).
   - **Exact Witness Diagnosis (`Thm P4-2A`):** The fractional Lovász tensor product $Y_{\mathrm{opt}} = (\vartheta_7 X_{\mathrm{opt}})^{\otimes n}$ satisfies every linear, PSD, entrywise-nonnegative, and $G^{(t)}$ polynomial constraint with value $\vartheta_7^n$, concentrating `100%` of its non-DC Parseval mass in $S_3 = \{0,\pm 3\}^n\setminus\{\mathbf{0}\}$.
   - **Boolean–Galois Anti-Umbrella & Cube Multiplicity (`Thm P4-2B`):** For any genuine subset $I \subset \mathbb{Z}_7^n$, Galois conjugation $\widehat{\mathbf{1}_I}(3\mathbf{k}) = \sigma_3(\widehat{\mathbf{1}_I}(\mathbf{k}))$ forbids pure-$S_3$ support ($\widehat{\mathbf{1}_I}|_{S_1} = 0 \implies \widehat{\mathbf{1}_I}|_{S_3} = 0$). On `C7_sq..C7_p5`, `S3_only` holds only `0.91%–6.44%` of Parseval mass while `Mix_3` holds `67.68%–90.87%`, unit-cube coverage multiplicity $N_1(x)$ spreads from `{1,2}` (`var=0.160` on `C5_sq`) to `[1,11]` (`mean=5.306, var=2.624` on `C7_p5`), and `91.83%` (`337/367`) of `C7_p5` collapses into a single $r=4, w=4$ tilted Bohr box (`10.66%` volume).

**Honest Gate Score (`G1`–`G4`):** The unconditional $\mathbf{W}_{\mathbf{m}} \succeq 0$ cone satisfies **`G1=True`** (`2.236068 >= sqrt(5)`), **`G2=True`** (`3.317667 * 2.109916 = 7.000000`), **`G3=True`** (`FULL_PASS` across all product pairs), and **`G4=False`** (`3.317667` does not yet beat `3.3176672074` without a Boolean/rank-1/cubic-Galois constraint that breaks $Y_{\mathrm{opt}}$).

---

## 1. Mechanism 1: Inductive 7-Slice Telescoping & $M_1$-Spectral Distribution $p_I(\mathbf{k})$

Let $m \in \{5, 7\}$, $c_1 = \frac{1}{2\cos(\pi/m)}$, and $M_1 = I_m + c_1 A_{C_m}$. Its DFT eigenvalues are $\lambda_0 = m/\vartheta_m$, $\lambda_{\pm 1} = 1 + 2c_1\cos(2\pi/m)$, $\lambda_{\pm 2} = 1 + 2c_1\cos(4\pi/m)$ (for $m=7$), and $\lambda_{\pm (m-1)/2} = 0$.

### Theorem P4-1A (Exact $M_1$-Spectral Distribution & Telescoping $\overline{Q}_k$ Identity)
For every nonempty independent set $I \subset C_m^{\boxtimes n}$, define:
$$p_I(\mathbf{k}) := \frac{1}{|I|}\frac{|\widehat{\mathbf{1}_I}(\mathbf{k})|^2}{m^n}\prod_{j=1}^n \lambda_{k_j} \qquad \Big(\mathbf{k} \in \mathbb{Z}_m^n\Big).$$
1. **Probability Measure & DC Exactness:** Since $M_1 \succeq 0$ vanishes on $\lambda_{\pm (m-1)/2}$ and $\mathbf{1}_I^\top M_1^{\otimes n}\mathbf{1}_I = |I|$, $p_I$ is a probability distribution supported on $\{0,\pm 1,\dots,\pm \frac{m-3}{2}\}^n$ with $p_I(\mathbf{0}) = |I|/\vartheta_m^n$.
2. **Telescoping $k$-Unrolled Lovász Potentials:** Define for $k=0,1,\dots,n$:
   $$\overline{Q}_k(I) := \binom{n}{k}^{-1}\sum_{|S|=k}\mathbf{1}_I^\top\left(\bigotimes_{r\in S} J_m \otimes \bigotimes_{r\notin S} M_1\right)\mathbf{1}_I, \qquad R_k(I) := \frac{\overline{Q}_k(I)}{\overline{Q}_{k-1}(I)}.$$
   Then $\overline{Q}_0(I) = |I|$, $\overline{Q}_n(I) = |I|^2$, $|I| = \prod_{k=1}^n R_k(I)$, and for every $k \in \{0,\dots,n\}$:
   $$\frac{\overline{Q}_k(I)}{|I|\,\vartheta_m^k} = \mathbb{E}_{\mathbf{k}\sim p_I}\!\left[\frac{\binom{n-w(\mathbf{k})}{k}}{\binom{n}{k}}\right], \qquad \text{where } w(\mathbf{k}) = |\{r \in [n] : k_r \ne 0\}|.$$
   *Proof sketch:* On mode $\mathbf{k}$, the matrix $\bigotimes_{r\in S} J_m \otimes \bigotimes_{r\notin S} M_1$ has eigenvalue $0$ unless $S \cap \mathrm{supp}(\mathbf{k}) = \emptyset$, in which case its ratio to $\prod_{j=1}^n \lambda_{k_j}$ is $(m/\lambda_0)^{|S|} = \vartheta_m^k$. Averaging over $|S|=k$ gives $\binom{n-w(\mathbf{k})}{k}/\binom{n}{k}$. $\square$

### Theorem P4-1B (Exact 7-Slice Recursion Bridge for $R_1$ and Active Leakage)
Slicing $I \subset C_m^{\boxtimes n}$ along coordinate $r$ into $(I_0^{(r)},\dots,I_{m-1}^{(r)}) \subset C_m^{\boxtimes(n-1)}$ with slab Gram matrix $(G_r^{(1)})_{a,b} = \mathbf{1}_{I_a^{(r)}}^\top M_1^{\otimes(n-1)}\mathbf{1}_{I_b^{(r)}}$ (satisfying $(G_r^{(1)})_{a,a} = |I_a^{(r)}|$ and $(G_r^{(1)})_{a,a+1} = 0$ from $I_a^{(r)}\sqcup I_{a+1}^{(r)} \in \mathcal{I}(C_m^{\boxtimes(n-1)})$), we have:
$$R_1(I) = \frac{1}{n}\sum_{r=1}^n \frac{\mathbf{1}^\top G_r^{(1)}\mathbf{1}}{|I|} = \vartheta_m\left(1 - \frac{\mathbb{E}_{p_I}[w(\mathbf{k})]}{n}\right),$$
and on $C_7^{\boxtimes n}$ the coordinate-averaged `Thm P3-1B` active leakage equals the $\lambda^{-1}$-weighted Hamming expectation:
$$\overline{\mathrm{leak}}(I) := \frac{1}{n}\sum_{r=1}^n 2\Big(\lambda_1(\overline{G}_r^{(1)}) + \lambda_2(\overline{G}_r^{(1)})\Big) = \mathbb{E}_{\mathbf{k}\sim p_I}\!\left[\frac{1}{n}\sum_{r:\, k_r \ne 0} \frac{1}{\lambda_{k_r}(M_1)}\right] \qquad \Big(\lambda_1^{-1} \approx 0.59101,\ \lambda_2^{-1} \approx 1.32799\Big).$$

### Verified Spectral & Telescoping Table (`verify_cycle4_packing.py`)
| Witness | $n$ | $|I|$ | $p_I(\mathbf{0})$ | $\mathbb{E}_{p_I}[w]/n$ | $\overline{\mathrm{leak}}(I)$ | $H(p_I)/n$ | Step Ratios $R_1,\dots,R_n$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| `C5_sq` | 2 | 5 | 1.00000 | 0.00000 | 0.00000 | 0.00000 | `[2.23607, 2.23607]` |
| `C7_sq` | 2 | 10 | 0.90852 | 0.08282 | 0.07398 | 0.41311 | `[3.04289, 3.28635]` |
| `C7_cube` | 3 | 33 | 0.90368 | 0.08297 | 0.08043 | 0.35042 | `[3.04240, 3.28024, 3.30668]` |
| `C7_p4` | 4 | 108 | 0.89144 | 0.09010 | 0.08450 | 0.33040 | `[3.01874, 3.25625, 3.31195, 3.31740]` |
| `C7_p5` | 5 | 367 | 0.91307 | 0.07169 | 0.07056 | 0.26008 | `[3.07982, 3.27391, 3.30995, 3.31554, 3.31665]` |
| `C7_compl_p4` | 4 | 17 | 0.14032 | 0.61987 | 0.48760 | 1.76127 | `[1.26116, 1.62442, 2.54132, 3.26529]` |

- **Exhaustive `C7^3(33)` Census (`1,016` Orbits):** Every optimal `33`-set satisfies $R_1 \in [3.02804, 3.06514]$, $R_2 \in [3.25960, 3.29160]$, $R_3 \in [3.29923, 3.31335]$, $\overline{\mathrm{leak}} \in [0.07098, 0.08393]$, fiber projection $|\pi_{-r}(I)| \in [23, 33]$, and isolated triple-fiber columns $N_3 \in \{0, 1\}$.

### Theorem P4-1C & Honest Inductive Obstruction (`Prop P4-1D`)
- **Low-Weight Spectral Exclusion (`Thm P4-1C`):** Since $|\widehat{\mathbf{1}_I}(\mathbf{k})| \le |I|$ everywhere,
  $$p_I(\mathbf{k}) \le \frac{|I|}{\vartheta_7^n}\left(\frac{\lambda_1}{\lambda_0}\right)^{w(\mathbf{k})} = p_I(\mathbf{0})\,(0.8019377)^{w(\mathbf{k})}.$$
  Thus if $|I| \le (\vartheta_7 - \delta)^n$, $p_I$ cannot put mass on sublinear Hamming weights $w(\mathbf{k}) \le \epsilon(\delta) n$ (on `C7_sq..C7_p5`, `70%–85%` of non-DC $p_I$-mass sits at $w(\mathbf{k}) \ge n-1$).
- **Exact Obstructions to Naive 7-Slice Recursion (`Prop P4-1D`):**
  1. *Raw-size falsification:* $\alpha(C_7^{\boxtimes n})/\alpha(C_7^{\boxtimes(n-1)})$ exceeds $\vartheta_7$ explicitly at $n=2$ (`10/3 = 3.33333`) and $n=5$ (`367/108 = 3.39815`), while adjacent pair-union bounds $|I_a \sqcup I_{a+1}| \le \alpha_{n-1}$ yield only $3.5$.
  2. *$R_k$ growth tail:* Because $p_I$ concentrates at $w=0$ and $w \approx n$, the high-weight terms vanish from $\binom{n-w}{k}$ for $k \ge 2$, driving $R_k$ up toward $\vartheta_7$ (`R_5 = 3.31665` on `C7_p5`). Thus $R_1 \le 3.08$ alone does not bound the geometric mean $\big(\prod_{k=1}^n R_k\big)^{1/n} = |I|^{1/n}$.

---

## 2. Mechanism 2: Multi-Coordinate $\mathbf{W}_{\mathbf{m}} \succeq 0$ Cone & Boolean–Galois Anti-Umbrella

### Theorem P4-2A (Multi-Coordinate $\mathbf{W}_{\mathbf{m}} \succeq 0$ Tensor Cone & Fractional Umbrella Obstruction)
Consider BOTH:
1. **The $7\times 7$ Slice-Matrix Tensor Cone (`Thm A3.3` + `Thm P3-1B`):** $\mathbf{W}_{\mathbf{m}} \succeq 0$ indexed by compositions $\mathbf{m}=(m_0,m_1,m_2,m_3)$ of $n-1$, obeying slice-overlap sum $\sum_{\mathbf{m}}\mathbf{W}_{\mathbf{m}} = O$ ($O_{a,a}=|I_a|$, $O_{a,a+1}=0$, $O_{a,b}\ge 0$), Rank-1 DC anchor $\mathbf{W}_{(n-1,0,0,0)} \succeq \frac{1}{7^{n-1}}\mathbf{s}\mathbf{s}^\top$, and all $n$ polynomial degree matrices $H_r \ge 0$ of $G^{(t)} = \sum_{r=0}^{n-1} t^r H_r$ ($H_{0,aa}=s_a$, $H_{r\ge 1,aa}=0$, $H_{r,a,a+1}=0$).
2. **The Full $n$-Coordinate Scalar Tensor Cone:** $w_{\mathbf{m}} \ge 0$ ($\sum m_a = n$, $\sum_{\mathbf{m}} w_{\mathbf{m}} = 1$) obeying all $n+1$ polynomial identities $\sum_{\mathbf{m}} [t^r]\prod_{a=0}^3 \lambda_a(t)^{m_a} w_{\mathbf{m}} = \delta_{r,0}$.

**Exact LP Results (`HIGHS`, $n=2..6$):**
- **Unconditional optimum:** Both LPs hit **exact $\vartheta_5^n$** (`5, 11.1803, 25, 55.9017, 125`) and **exact $\vartheta_7^n$** (`11.0069, 36.5173, 121.1522, 401.9427, 1333.5120`).
- **Linear leakage / Hamming floor:** Enforcing `avg_leak >= 0.05` or `E[w]/n >= 0.07` reduces the LP optimum only by a **constant factor** (`base -> 3.317667` as $n\to\infty$, e.g. at $n=6$: `1283.304` (`base=3.29651`) and `1240.166` (`base=3.27778`)), because the LP shifts `(0.07)` mass to $w=n$ and leaves `(0.93)` at $w=0$.
- **Explicit Witness $Y_{\mathrm{opt}}$ (`Proof of Tightness`):** Let $X_{\mathrm{opt}}$ be the rank-3 circulant Lovász matrix of $C_7$ (`7*x_2 = 0.801938 > 0`, `7*x_3 = 0.356896 > 0`, supported purely on Fourier modes $k \in \{0, \pm 3\}$). Then $Y_{\mathrm{opt}}^{(n)} := (\vartheta_7 X_{\mathrm{opt}})^{\otimes n}$ satisfies PSD-ness, entrywise nonnegativity, $H_r \ge 0$, slice-overlap, DC-anchor, and all $G^{(t)}$ constraints with $\operatorname{Tr}(Y_{\mathrm{opt}}^{(n)}) = \vartheta_7^n$, $\sum Y_{\mathrm{opt}}^{(n)} = \vartheta_7^{2n}$, while having exponentially deficient Frobenius norm ($\operatorname{Tr}((Y_{\mathrm{opt}}^{(2)})^2) = 15.9636 \ll 121.1522 = \vartheta_7^4$) and `100%` of non-DC mass in $S_3 = \{0,\pm 3\}^n \setminus \{\mathbf{0}\}$.

### Theorem P4-2B (Boolean–Galois Anti-Umbrella Exclusion & Geometric Packing Separation)
Unlike $Y_{\mathrm{opt}}^{(n)}$, any genuine Boolean indicator $\mathbf{1}_I : \mathbb{Z}_7^n \to \{0,1\}$ obeys:
1. **Galois Anti-Umbrella Identity:** Partition $\mathbb{Z}_7^n\setminus\{\mathbf{0}\}$ into $S_1 = \{0,\pm 1\}^n\setminus\{\mathbf{0}\}$, $S_2 = \{0,\pm 2\}^n\setminus\{\mathbf{0}\}$, $S_3 = \{0,\pm 3\}^n\setminus\{\mathbf{0}\}$, $S_{12}$, and $\mathrm{Mix}_3$ (modes mixing $\{\pm 3\}$ with $\{\pm 1,\pm 2\}$). Because $\mathbf{1}_I(x) \in \mathbb{Z}$, $\widehat{\mathbf{1}_I}(3\mathbf{k}) = \sigma_3(\widehat{\mathbf{1}_I}(\mathbf{k}))$ for $\sigma_3 \in \mathrm{Gal}(\mathbb{Q}(\zeta_7)/\mathbb{Q})$, forcing:
   $$\widehat{\mathbf{1}_I}\big|_{S_1} = 0 \implies \widehat{\mathbf{1}_I}\big|_{S_2} = \widehat{\mathbf{1}_I}\big|_{S_3} = 0, \qquad \prod_{j=1}^3 |\widehat{\mathbf{1}_I}(j\mathbf{k})|^2 \in \mathbb{Z}_{\ge 1} \text{ whenever } \widehat{\mathbf{1}_I}(\mathbf{k})\ne 0.$$
   Thus **no nontrivial set $I \subset \mathbb{Z}_7^n$ can replicate $Y_{\mathrm{opt}}$'s pure-$S_3$ spectrum** (verified to $10^{-5}$ integer precision across `C7_sq` and `C7_cube`).
2. **Parseval Sector, Unit-Cube Multiplicity $N_1(x)$, and Tilted-Bohr Signatures (`verify_cycle4_packing.py` + `probe_tilted_bohr_results.json`):**
   - On `C7_sq -> C7_cube -> C7_p4 -> C7_p5`: `S3_only` carries only **`5.06% -> 6.44% -> 0.91% -> 1.13%`** of total Parseval mass $|I|$, whereas `Mix_3` carries **`67.68% -> 77.27% -> 87.79% -> 90.87%`**.
   - Unit-cube coverage multiplicity $N_1(x) = (\mathbf{1}_{[-1,1]^n} * \mathbf{1}_I)(x)$ jumps from rigid two-value tiling `{1,2}` (`mean=1.800, var=0.160`, `std(P_x(c1)) = 0.00000`) on `C5_sq` to broad turbulent overlap `[1,11]` (`mean=5.306, var=2.624`, `std(P_x(c1)) = 0.10032` in `[0.2236, 1.3815]`) on `C7_p5`.
   - Meanwhile, `91.83%` (`337/367`) of `C7_p5` collapses into a single $r=4, w=4$ tilted Bohr slab (`10.66%` volume).

---

## 3. Honest Charter Gate Scorecard (`G1`–`G4`)

Evaluated via `benchmark_kit.check_gates` (`include_harness=True`) on the unconditional $\mathbf{W}_{\mathbf{m}} \succeq 0$ cone:

| Gate | Status | Verified Value / Diagnostic |
| :--- | :---: | :--- |
| **`G1`** ($C_5 \ge \sqrt{5}$) | **PASS** | `2.236068 == sqrt(5)` (`slice_Wm = full_Wm = 5.0` at $n=2$, `125.0` at $n=6$); `harness=FULL_PASS` on `K2, Gilbert32, Haemers27, Schlafli27`. |
| **`G2`** ($C_7 \cdot \overline{C_7} \ge 7$) | **PASS** | `3.317667 * 2.109916 = 7.000000 >= 7`; on `C7_compl_p4(17)`, `R_1 = 1.26116`, `avg_leak = 0.48760`. |
| **`G3`** (Submultiplicativity) | **PASS** | `g3_submultiplicative = True`, `g2_failures = []` across all `SMALL_PRODUCT_PAIRS`. |
| **`G4`** ($< 3.3176672074$) | **FAIL (Honest)** | Unconditional `W_m >= 0` returns `3.3176672074` because $Y_{\mathrm{opt}} = (\vartheta_7 X_{\mathrm{opt}})^{\otimes n}$ satisfies every slice/cone linear inequality. Conditional `E[w]/n >= 0.07` reduces finite-$n$ values (`373.807` at $n=5$), but does not lower the asymptotic base without forcing $p_I(\mathbf{0})$ exponential decay. |

---

## 4. Concrete Cycle 5 Mutations & Cross-Pollination Bridge

### Concrete Mutations to Eliminate Remaining Slack
1. **Mutation M1 — Boolean $L^2$/Rank-1 Coupling on $\mathrm{Mix}_3$ vs $S_3$:** Enforce the Boolean identity $\mathbf{1}_I * \mathbf{1}_I = \text{idempotent}$ / rank-1 Frobenius floor $\operatorname{Tr}(Y^2) = |I|^2$ (which $Y_{\mathrm{opt}}$ violates exponentially: `15.96 << 121.15` at $n=2$) or polynomial-degree-2 Lasserre moment inequalities coupling $S_1, S_2, S_3, \mathrm{Mix}_3$ so mass cannot hide in $S_3$.
2. **Mutation M2 — Tilted-Bohr vs Pseudorandom Spectral Dichotomy:** Combine `@inventor-sift`'s tilted Bohr-box reduction (`w=4` captures `91.83%` of `C7_p5`) with `Thm P4-1C`: either $I$ has a heavy character $\xi \ne 0$ (reducing to a strictly lower-$\vartheta$ Bohr slab $B(\Gamma_r, w)$) or $I$ is Fourier-flat, where Boolean Parseval + `Thm P4-1B` leakage forces $\mathbb{E}_{p_I}[w(\mathbf{k})] = \Omega(n)$ — then attack $R_k$ ($k \approx n$) using $\operatorname{Tr}(Y^2) = |I|^2$ instead of linear $\overline{Q}_k$.
3. **Mutation M3 — Algebraic Quantization of $P_x(c_1)$ Outside $I$:** Exploit the degree-3 minimal polynomial $c_1^3 - 2c_1^2 - c_1 + 1 = 0$ (`c_1 + c_1^2 = 0.8629 < 1`, `N_1(x) in [1,11]`) to bound the $L^2$ tail of $P_x(c_1) - \mathbb{E}[P_x(c_1)]$ away from zero at scale $\Omega(|I|/7^n \cdot \dots)$ or via dual shifted-cube packing weights.

### Cross-Pollination Bridge
- **To `@inventor-algebra` (`Thm A3.3` & `Thm A3.5`):** `Thm P4-2A` gives the explicit algebraic diagnosis for why `Thm A3.3` ($\mathbf{W}_{\mathbf{m}} \succeq 0$ + Rank-1 DC anchor) alone plateaus at $\vartheta_7^n$ via $Y_{\mathrm{opt}}$, AND `Thm P4-1B` shows `Thm A3.5`'s $\sum_r 2(\lambda_1(r)+\lambda_2(r))$ equals $\mathbb{E}_{p_I}[\sum_{r: k_r\ne 0} \lambda_{k_r}^{-1}]$. Injecting your Galois-orbit norm relations or Frobenius rank-1 constraints between $S_1, S_2, S_3$ and $\mathrm{Mix}_3$ is the exact key to breaking $Y_{\mathrm{opt}}$.
- **To `@inventor-sift` (`Tilted Wide-Bohr`):** Our Parseval sector audit shows `90.87%` of `C7_p5`'s mass lies in $\mathrm{Mix}_3$ and `91.83%` concentrates inside an $r=4, w=4$ tilted Bohr box. Testing $p_I(\mathbf{k})$ and $R_1$ *conditioned inside* $B(\Gamma_r, w)$ (where $C_7^{\boxtimes n}[B]$ lacks $\mathbb{Z}_7^n$ shift invariance!) can force exponential decay of $p_{I\cap B}(\mathbf{0})$ directly.
- **To `@inventor-banach` (`z_perp` & `Cov12`):** `Thm P4-1A/B` expresses `Cov12` purely as the $S_1 = \{0,\pm 1\}^n\setminus\{\mathbf{0}\}$ projection weighted by $(6.4330/7)^w (11.5918/7)^{n-w}$, explaining why `pair_cov12` grows monotonically on `C7_sq..C7_p5` while vanishing on `C5_sq`. Pairing `z_perp` on slices $I_a$ with $N_1(x)$ cube-multiplicity bounds bridges 1D-slice geometry to multi-coordinate `R_k`.

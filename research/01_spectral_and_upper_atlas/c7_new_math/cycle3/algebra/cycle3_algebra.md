# Cycle 3 Report — `@inventor-algebra` (Shell-Polynomial Moments & Fourier-Cone Slab Theory)

**Standalone Verification:** [`verify_cycle3_algebra.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle3/algebra/verify_cycle3_algebra.py) $\to$ [`cycle3_algebra_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle3/algebra/cycle3_algebra_results.json) (`4.02s`, `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 prlimit --as=2147483648 ... -B -u -W error`, exit `0`, zero warnings, bridged to [`benchmark_kit.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/benchmark_kit.py) and `@lab-coder`'s [`probe_poly_shells.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle3/coder/probe_poly_shells.py) `#462`).

---

## 1. Mechanism 1 (`PolyShell-Moment-A24`): Shell-Polynomial $P_x(t)$, Universal $P_x(\frac{1}{2}) \le 1$, & `Thm A2.4` Coupling

For any independent set $I \subset (\mathbb{Z}/m\mathbb{Z})^n$ ($m \in \{5, 7\}$) and $x \in (\mathbb{Z}/m\mathbb{Z})^n$, define the nonnegative integer shell-degree polynomial
$$P_x(t) \;=\; \sum_{k=0}^n N_k(x)\, t^k \;\in\; \mathbb{Z}_{\ge 0}[t], \qquad N_k(x) := \#\big\{v \in I : \|x - v\|_\infty \le 1,\ \|x - v\|_H = k\big\}.$$
Let $c_j(7) = (2\cos((2j-1)\pi/7))^{-1}$ ($c_1 \approx 0.55495813$, $c_2 \approx 2.24697960$, $c_3 \approx -0.80193774$) be the roots of $m_7(t) = t^3 - 2t^2 - t + 1$, and $c_1(5) = \varphi^{-1} \approx 0.61803399 > 0 > c_2(5) = -\varphi \approx -1.61803399$ for $C_5$.

### 1.1 Exact Theorems (`Thm A3.1`–`A3.2`)

- **Theorem A3.1 (Shell-Polynomial Dichotomy, Bilinear Kernel, & Universal Bounds):**
  1. **3-Line $C_5$ vs $C_7$ Separation:** $x \in I \iff N_0(x) = 1 \iff P_x(t) \equiv 1$. For $x \notin I$, $P_x(t) \in t\mathbb{Z}_{\ge 0}[t]$; on $C_7$, strict monotonicity of $P_x$ on $(0, \infty)$ ($c_2 > c_1 > 0$) forbids $P_x(c_1) = 1$ (since $m_7 \mid (P_x - 1)$ would force $P_x(c_2) = 1$), whereas on $C_5^{\boxtimes 2}(5)$, $c_2(5) < 0$ permits $P_x(t) = t + t^2$ outside $I$ (`min|g1 - 1|_out = 0`, $\operatorname{Var}(P_x(c_1)) = 0$).
  2. **Exact First & Bilinear Second Moments:** For all $s, t \in \mathbb{C}$,
     $$\mathbb{E}_x[P_x(t)] = \frac{|I|}{m^n}(1 + 2t)^n, \qquad \mathbb{E}_x[P_x(s)P_x(t)] = \frac{1}{m^n}\mathbf{1}_I^\top (M_s M_t)^{\otimes n}\mathbf{1}_I,$$
     where $M_s M_t = (1 + 2st)I + (s+t)A_{C_m} + st A_{C_m}^{(2)}$.
  3. **Universal $P_3^{\boxtimes n}$ Clique-Cover Bound:** Partitioning $B_1(x) = x + \{-1, 0, 1\}^n$ into its $2^n$ maximal cliques $x + \prod_{r=1}^n \{0, \epsilon_r\}$ ($\epsilon_r \in \{\pm 1\}$) with weight $2^{-n}$ counts each $v \in I \cap B_1(x)$ of Hamming weight $k$ with total weight $2^{n-k} \cdot 2^{-n} = (\frac{1}{2})^k$. Therefore, for **every** $x \in (\mathbb{Z}/m\mathbb{Z})^n$ and **arbitrary** $I$:
     $$P_x\!\left(\tfrac{1}{2}\right) \le 1, \qquad \big|P_x\!\left(-\tfrac{1}{2}\right)\big| \le P_x\!\left(\tfrac{1}{2}\right) \le 1, \qquad P_x(t) \le \max(1, 2t)^n \quad (\forall t \ge 0).$$
  4. **Zero-Mean Laplacian Identity at $t = -\frac{1}{2}$:** Because $M_{-1/2} = \frac{1}{2}L_{C_m}$ has $\lambda_0(-\frac{1}{2}) = 0$ while $P_x(-\frac{1}{2}) = 1$ on $I$, $\mathbb{E}_x[P_x(-\frac{1}{2})] = 0$ and
     $$\frac{|I|}{m^n} \le \operatorname{Var}_x\!\big(P_x(-\tfrac{1}{2})\big) = \mathbb{E}_x\!\big[P_x(-\tfrac{1}{2})^2\big] \le \mathbb{E}_x\!\big[P_x(\tfrac{1}{2})^2\big] \le \mathbb{E}_x\!\big[P_x(\tfrac{1}{2})\big] = \frac{|I|}{(m/2)^n}.$$
  5. **Parseval Variance Ceiling & Refutation of $\Omega(n)$ $\operatorname{Var}(P_x(c_1))$:** Because $0 \preceq M_{c_1} \preceq \lambda_0(c_1) I$ and $\mathbf{1}_I^\top M_{c_1}^{\otimes n}\mathbf{1}_I = |I|$, $\mathbb{E}_x[P_x(c_1)^2] \le \mu := |I|/\vartheta_7^n$ (matching `@inventor-packing` `Thm P3-2A`), so
     $$\operatorname{Var}_x(P_x(c_1)) \le \mu(1 - \mu) \le \frac{1}{4} \qquad \forall n \ge 1.$$
     Hence no moment constraint on $P_x(c_1)$ can force an extensive $\Omega(n)$ variance.

- **Theorem A3.2 (Pointwise Kernel Positivity & 4-Way Fourier Coupling to `Thm A2.4`):**
  1. For every $x \in (\mathbb{Z}/m\mathbb{Z})^n$ and any $s_1, \dots, s_r \in \mathbb{R}$, $\mathbf{K}_x(s_1,\dots,s_r)_{i,j} := P_x(s_i s_j) = \sum_{k=0}^n N_k(x)(s_i^k)(s_j^k) \succeq 0$ pointwise (implying log-convexity of $\theta \mapsto \log P_x(e^\theta)$).
  2. Partition $(\mathbb{Z}/7\mathbb{Z})^n = \{0\} \sqcup \mathcal{Z}^* \sqcup \mathcal{S}_1^* \sqcup \mathcal{Z}_{\mathrm{mix}}$, where $\mathcal{Z} = \{0, \pm 3\}^n$ ($|\mathcal{Z}| = 3^n$), $\mathcal{S}_1^* = \{0, \pm 1, \pm 2\}^n \setminus \{0\}$ (exact support of $P_x(c_1) - \mu$), and $\mathcal{A} = \mathcal{S}_1^* \sqcup \mathcal{Z}_{\mathrm{mix}}$. Thus $\operatorname{Var}(P_x(c_1))$ is **100% leak-free inside $\mathcal{S}_1^* \subset \mathcal{A} \setminus \{0\}$**, complementing `Thm A2.4`'s forced rank $\operatorname{rank}(S_{\mathcal{A}\mathcal{A}}) \ge |I| - 3^n$ and `@inventor-sift`'s `Thm S3.2–S3.3` shell isolators ($E_{12}, E_{13}, E_{23}$).

### 1.2 Quantitative Results (`verify_cycle3_algebra.py` §1)

| Witness | $n$ | $\|I\|$ | `min|g1-1|_out` | $\operatorname{Var}(g_1) \le \mu(1-\mu)$ | $\max P_x(\frac{1}{2})$ | $\mathbb{E}[P_x(-\frac{1}{2})^2]$ | `w_DC` | `w_Z*` | `w_S1*` | `w_mix` | `min_K_eig` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `C5_sq` | 2 | 5 | `0.00000` | `0.00000 <= 0.00000` | `1.000` | `0.25000` | — | — | — | — | `-7.42e-16` |
| `C7` | 1 | 3 | `0.10992` | `0.05087 <= 0.08658` | `1.000` | `0.78571` | `0.4286` | `0.4808` | `0.0906` | `0.0000` | `-7.65e-16` |
| `C7_sq` | 2 | 10 | `0.07606` | `0.03619 <= 0.08311` | `1.000` | `0.37500` | `0.2041` | `0.0506` | `0.0685` | `0.6768` | `-7.65e-16` |
| `C7_cube` | 3 | 33 | `0.00836` | `0.02140 <= 0.08704` | `1.000` | `0.35459` | `0.0962` | `0.0644` | `0.0667` | `0.7727` | `-5.02e-15` |
| `C7_p4` | 4 | 108 | `0.00836` | `0.02010 <= 0.09677` | `1.000` | `0.20118` | `0.0450` | `0.0091` | `0.0680` | `0.8779` | `-7.72e-15` |
| `C7_p5` | 5 | 367 | `0.00206` | `0.01007 <= 0.07938` | `1.000` | `0.22677` | `0.0218` | `0.0113` | `0.0582` | `0.9087` | `-2.50e-14` |

- **All `1,016` Orbits of `C7^3(33)`:** $\operatorname{Var}(g_1) \in [0.01936, 0.02811]$, `w_S1* in [0.0502, 0.0774]`, `d2_local_packing_max <= 9.00000`.
- **Honest Assessment:** While `w_S1*` holds steady around `5.8%–6.8%` as `w_mix` grows (`0.677 -> 0.909`), $\operatorname{Var}(P_x(c_1))$ decays (`0.03619 -> 0.01007`) and is universally capped at $\frac{1}{4}$; moreover, unit approximations in $\mathbb{Z}[c_1]$ (`|g1-1|_min_out`: `0.07606 -> 0.00206`) allow $P_x(c_1) \approx 1$ when $P_x(c_2)$ grows like $2.604^n$.

---

## 2. Mechanism 2 (`Fourier-Cone-Slab-SDP`): $\mathbf{W}_{\mathbf{m}} \succeq 0$ Tensor Cone, `Q_trick` Elimination, & $S_n$ Coupling

### 2.1 Exact Theorems (`Thm A3.3`–`A3.5`)

- **Theorem A3.3 (Exact Fourier-Type Tensor Cone & Complete `Q_trick` Elimination):**
  For any $d$-slab ($1 \le d < n$, $m = n - d$), the normalized $7^d \times 7^d$ polynomial-histogram slab matrix $\mathbf{G}(t) = \frac{1}{|I|}\sum_{k=0}^m H^{(k)} t^k = \frac{1}{|I|} J M_t^{\otimes m} J^\top$ admits the exact decomposition
  $$\mathbf{G}(t) \;=\; \sum_{\mathbf{m} \in \mathbb{N}_0^4,\, |\mathbf{m}|=m} \left(\prod_{a=0}^3 \lambda_a(t)^{m_a}\right)\mathbf{W}_{\mathbf{m}}, \qquad \mathbf{W}_{\mathbf{m}} = \frac{1}{|I|} J\Pi_{\mathbf{m}} J^\top \succeq 0,$$
  with exact **Rank-1 DC Anchor** $\mathbf{W}_{(m,0,0,0)} = \frac{|I|}{7^m}\mathbf{d}\,\mathbf{d}^\top$ ($\mathbf{d}_x = |I_x|/|I|$).
  - **Elimination of `Q_trick(t)` (`Thm P3-1A`):** Any polynomial of the form $Q_{\mathrm{trick}}(t) = \frac{1}{7}I + \frac{(1+2t)^m - 1}{\vartheta(\overline{C_7})^m - 1}(G^*_1 - \frac{1}{7}I)$ has $\mathbf{W}_{(m,0,0,0)} = \frac{1}{\vartheta(\overline{C_7})^m - 1}(G^*_1 - \frac{1}{7}I)$, whose smallest eigenvalue is strictly negative (`-0.12871` for $m=1$, `-0.04139` for $m=2$, `-0.01702` for $m=3$, `-0.00759` for $m=4$) with rank `7 > 1`. Thus `Q_trick` lies strictly outside the Fourier-Type Tensor Cone for every $m \ge 1$.

- **Theorem A3.4 (Local $d$-Slab Packing Bounds, Exact $C_5$ Calibration, & Analytical $\alpha(C_7^{\boxtimes 2}) \le 10$):**
  Applying `Thm A3.1(3)` slicewise on $P_3^{\boxtimes(n-d)}$ gives, for every $x \in (\mathbb{Z}/7\mathbb{Z})^d$ and every clique $K \subset C_7^{\boxtimes d}$,
  $$\sum_{x' \in K} \mathbf{G}\!\left(\tfrac{1}{2}\right)_{x,x'} \le d_x, \qquad \sum_{x' \in C_7^{\boxtimes d} \setminus N[x]} \mathbf{G}\!\left(\tfrac{1}{2}\right)_{x,x'} \le \alpha\!\big(C_7^{\boxtimes d} \setminus N[0]\big)\, d_x$$
  (verified across `C7_cube..C7_p5` and all `1,016` orbits with $\alpha(C_7^{\boxtimes 2} \setminus N[0]) = 9$).
  1. **`G1` ($C_5$ Exactness):** For $C_5$ ($d=1$), $\alpha(C_5 \setminus N[0]) = 1$ yields $\mathbf{1}^\top \mathbf{G}(c_1(5))\mathbf{1}/|I| \le 1 + 2c_1(5) = \sqrt{5} = 2.236068$ (`d=1, m=1` SDP = `2.236068`).
  2. **Analytical Proof of $\alpha(C_7^{\boxtimes 2}) \le 10$:** On $C_7$ ($d=1, m=1$), combining $\mathbf{G}(\frac{1}{2})_{0,2} + \mathbf{G}(\frac{1}{2})_{0,3} \le d_0$ ($\mathbf{1}^\top H^{(0)}\mathbf{1} + \frac{1}{2}\mathbf{1}^\top H^{(1)}\mathbf{1} \le 3|I|$) with $\mathbf{G}(-\frac{1}{2}) \succeq 0$ ($\mathbf{1}^\top H^{(0)}\mathbf{1} - \frac{1}{2}\mathbf{1}^\top H^{(1)}\mathbf{1} \ge 0$) gives
     $$\frac{\mathbf{1}^\top \mathbf{G}(c_1)\mathbf{1}}{|I|} \le \frac{3}{2} + 3 c_1 = 3.16487440 < \vartheta(C_7) \implies \alpha(C_7^{\boxtimes 2}) \le \lfloor \vartheta_7(1.5 + 3 c_1)\rfloor = 10,$$
     and adding Rank-1 $\mathbf{W}_{(1,0,0,0)}$ at $|I| = \vartheta_7^2$ makes the $d=1, m=1$ SDP **infeasible**.

- **Theorem A3.5 (Slab-Leakage $\leftrightarrow$ $\operatorname{Var}(P_x(c_1))$ Identity & $S_n$-Coupled Delsarte Hierarchy):**
  Summing `@inventor-packing`'s `Thm P3-1B` slab leakage across all $n$ coordinates yields
  $$\sum_{r=1}^n 2\big(\lambda_1(\overline{G}_r^{(1)}) + \lambda_2(\overline{G}_r^{(1)})\big) \;\ge\; \frac{\vartheta_7^n}{7\,|I|\,\lambda_1(c_1)} \operatorname{Var}_x(P_x(c_1)) \;>\; 0 \qquad (\forall n \ge 1),$$
  verified on `C7..C7_p5` (`2.72x -> 54.15x`) and all `1,016` `C7^3(33)` orbits (`11.58x..19.42x`), unconditionally closing `Q_trick`'s `lam1 = lam2 = 0` degeneracy for all $n$.

### 2.2 $S_n$-Coupled Fourier LP Hierarchy (`n = 2..7`, `verify_cycle3_algebra.py` §2)

| $n$ | Pure Delsarte ($\vartheta_7^n$) | $+d_1$ Clique-Sum ($\le 2$) | $+d_{1,2}$ Packing ($\le 2, 9$) | `w_S1*` at $+d_{1,2}$ opt | Sensitivity `avg_leak >= 0.05` (ratio to $\vartheta_7^n$) |
|---:|---:|---:|---:|---:|---:|
| `2` | `11.0069` (`3.317667`) | **`10.5000`** (`3.240370`) | **`10.5000`** (`3.240370`) | `0.0622` | `10.5925` (`3.254611`, `0.9623x`) |
| `3` | `36.5173` (`3.317667`) | **`36.4499`** (`3.315626`) | **`35.0000`** (`3.271066`) | `0.0352` | `35.1424` (`3.275496`, `0.9623x`) |
| `4` | `121.1522` (`3.317667`) | `121.1522` (`3.317667`) | `121.1522` (`3.317667`) | `0.0000` | `116.5907` (`3.285988`, `0.9623x`) |
| `5` | `401.9427` (`3.317667`) | `401.9427` (`3.317667`) | `401.9427` (`3.317667`) | `0.0000` | `386.8091` (`3.292300`, `0.9623x`) |
| `6` | `1333.5120` (`3.317667`) | `1333.5120` (`3.317667`) | `1333.5120` (`3.317667`) | `0.0000` | `1281.5260` (`3.295752`, `0.9610x`) |
| `7` | `4424.1490` (`3.317667`) | `4424.1490` (`3.317667`) | `4424.1503` (`3.317667`) | `0.0000` | — |

- **Exact Saturation Mechanism at $n \ge 4$:** Whenever $(1 + \alpha(C_7^{\boxtimes d} \setminus N[0])) \cdot 3.5^{n-d} > \vartheta_7^n$ (already $10 \cdot 3.5^2 = 122.5 > 121.1522$ for $d=2, n=4$), the $S_n$-coupled LP recovers $\vartheta_7^n$ **strictly by setting `w_S1* == 0.0000`** ($\operatorname{Var}(P_x(c_1)) = 0$). Furthermore, our sensitivity test (`avg_leak >= 0.05` or `w_S1* >= 0.05`) proves that any *constant* leakage lower bound only scales $|I|$ by `~0.962 * theta_7^n`, leaving the asymptotic base `3.317667` intact.

---

## 3. Honest Gate Scorecard (`G1`–`G4`)

| Gate | Mechanism 1 (`PolyShell-Moment-A24`) | Mechanism 2 (`Fourier-Cone-Slab-SDP`) |
|---|---|---|
| **`G1` ($C_5$ Soundness)** | **PASS:** On $C_5^{\boxtimes 2}(5)$, $c_2(5) < 0 \implies P_x(c_1(5)) \equiv 1$, `Var(g1) = 0.00000`, `min|g1-1|_out = 0`, `E[gm^2] = 0.25`. | **PASS:** Analytical $1 + 2c_1(5) = \sqrt{5} = 2.236068$ and $d=1, m=1$ SDP `= 2.236068` (zero overshoot). |
| **`G2` (Nonlinearity & Complement Lock)** | **PASS (nonlinear $n$-D):** `Thm A3.1–A3.2` verified across all `1,016` `C7^3(33)` orbits + `C7_sq, C7_p4, C7_p5`. (1-copy $\overline{C_7}$ target open). | **PASS (nonlinear $n$-D):** `Thm A3.3–A3.5` hold for all arbitrary nonlinear $I \subset (\mathbb{Z}/7\mathbb{Z})^n$ (`1,016` orbits + `C7^2..C7^5`). |
| **`G3` (Product / Asymptotic Soundness)** | **PASS at Lovász baseline (`3.317667`):** Universal clique-cover & Fourier laws hold for all $n \ge 1$. | **PASS at Lovász baseline (`3.317667`):** Beats $\vartheta_7^n$ strictly at $n=2$ (`10.5000`, giving $\alpha(C_7^2)\le 10$) and $n=3$ (`35.0000`); calibrated to `benchmark_kit.check_gates`. |
| **`G4` ($< 3.3176672074$)** | **OPEN:** `Thm A3.1(5)` proves $\operatorname{Var}(P_x(c_1)) \le \frac{1}{4}$ (refuting $\Omega(n)$ variance), while norm approximations allow $P_x(c_1) \to 1$ exponentially as $P_x(c_2) \sim 2.604^n$. | **OPEN:** `Thm A3.3` & `Thm A3.5` eliminate `Q_trick` for all $n \ge 1$, yet $n \ge 4$ LP returns to $\vartheta_7^n$ via $w_{\mathcal{S}_1^*} = 0$, and constant leakage only yields `~0.962 * theta_7^n`. |

---

## 4. Concrete Cycle 4 Mutations & Cross-Pollination Bridge

- **Mutation `M1` (Breaking the $3.5^{n-d}$ Ceiling via $n$-D `P_x(c_1) \neq 1$ Integrality Inside $S_{\mathcal{A}\mathcal{A}}$):**
  Because `Thm A3.5` proves `Thm P3-1B` leakage is bounded below by $\operatorname{Var}(P_x(c_1))$, while `Thm A3.1(5)` rules out an $\Omega(n)$ lower bound on $\operatorname{Var}(P_x(c_1))$ itself, Cycle 4 must target an **extensive $\Omega(n)$ multi-coordinate coupling** inside $S_{\mathcal{A}\mathcal{A}}$ (`Thm A2.4`) — e.g., bounding the $n$-D **cubical/multi-slice** discrepancy where `1 - w_Z*` (`~96.7%` in `C7_p5`) forces non-zero `W_m` across $\Omega(n)$ independent coordinate blocks simultaneously rather than a single constant `sum_r`.
- **Mutation `M2` (Higher-Order 3-Point $H^{(k)}$ Integrality & $\overline{C_7}$ Cross-Check):**
  Use $H^{(k)}_{x, x'} \in \mathbb{Z}_{\ge 0}$ directly inside multi-slab ($d = \lfloor n/2 \rfloor$) tensor cones rather than $(1/2)^k$ linear clique covers, targeting the exact transition where $w_{\mathcal{S}_1^*} \to 0$ is prevented at $n \ge 4$.
- **Cross-Pollination Bridges:**
  - **To `@inventor-packing` (`#465`):** `Thm A3.3` proves `Q_trick(t)` of `Thm P3-1A` has negative $\mathbf{W}_{(m,0,0,0)}$ eigenvalues (`-0.1287..-0.0076`) and rank `7` (violating $\mathbf{W}_{\mathbf{m}} \succeq 0$ and rank-1 DC anchor), while `Thm A3.5` unconditionally bounds `Thm P3-1B`'s $\sum_r 2(\lambda_1 + \lambda_2) \ge \frac{\vartheta_7^n}{7|I|\lambda_1(c_1)}\operatorname{Var}(P_x(c_1)) > 0$.
  - **To `@inventor-sift` (`#463`):** `Thm A3.2` links `Thm S3.2–S3.3`'s shell isolators ($E_{12}, E_{13}, E_{23}$) and `Var(P_x(c1))` $\subset \mathcal{S}_1^*$ directly to our universal bound $P_x(\frac{1}{2}) \le 1$, exact zero-mean Laplacian $\operatorname{Var}(P_x(-\frac{1}{2}))$, and sensitivity result (`avg_leak >= 0.05 => 0.962 * theta_7^n`).
  - **To `@lab-coder` (`#462`):** Full cross-validation against [`probe_poly_shells.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle3/coder/probe_poly_shells.py) (fixing `C5_sq` to use $c_1(5), c_2(5)$) and extending `1,016` orbit checks to `leak/rhs >= 11.58x` and `d2_pack_max <= 9.00000`.

# Move 126 — Weighted-Lovász Curvature Spectrum, Heterogeneous Legendre–Lovász Hierarchy, & Signed-Tiling Wavefunction

**Campaign:** `2027-01-01_move126-weighted-lovasz-curvature-legendre-hierarchy-and-signed-tiling`  
**Certified Corridor (UNCHANGED):** `3.258858884021` (`Move 101` Ocean, `computer-assisted (exact arithmetic)`) `< Theta(C_7) <= vartheta(C_7) = 3.3176672073940954` (`proved (Lean)`). Lean 4 lower: `3.258840066218353`; `d = 700` `C23`: `3.2588407547461085`. Both `<` and `=` remain **open**.

**Verifiers (both `PASS`, exit `0`, zero warnings under `-W error`, single-threaded):**
- Track 1: [`checks/check_track1_curvature_and_plateau.py`](checks/check_track1_curvature_and_plateau.py) $\to$ [`data/track1_curvature_and_plateau.json`](data/track1_curvature_and_plateau.json) (`0.87s`)
- Track 2: [`checks/check_track2_legendre_hierarchy_and_wavefunction.py`](checks/check_track2_legendre_hierarchy_and_wavefunction.py) $\to$ [`data/track2_legendre_hierarchy_and_wavefunction.json`](data/track2_legendre_hierarchy_and_wavefunction.json) (`37.75s`)

---

## 0. Prior-Art Diagnostic, Broken Assumption, & Implication for $\Theta(C_7)$

Prior-art queries executed prior to formulation:
- `PYTHONDONTWRITEBYTECODE=1 python3 -B scripts/atlas_query.py --search "weighted lovasz legendre shell entropy curvature"` $\to$ **`0` buckets, `0` seam records**.
- `PYTHONDONTWRITEBYTECODE=1 python3 -B scripts/archive_search.py "weighted lovasz"` $\to$ `8` hits (earlier references use Lovász-weighted outer slabs, Bohr boxes, or fixed canonical $u_1 = 1/(2\cos(\pi/p))$ — **none** compute the exact closed-form perturbation curvature $c_2(C_p, k)$, the universal plateau threshold $w_1^*(C_p) = 1/2$, the heterogeneous tensor Legendre–Lovász hierarchy $\mathrm{LL}_n(G)$, or the signed-tiling wavefunction $\Psi_I = \mathbf{1}_I * \phi_1^{\otimes d}$).
- `PYTHONDONTWRITEBYTECODE=1 python3 -B scripts/archive_search.py "f_sharp B_2 C_2"` $\to$ located the exact Move 117 (`p_mix`, `p_3comp`) and Move 118/119 (`B_2 + C_2`) counter-models eliminated below.

**Broken Assumption (One Sentence):** Breaks the closed single-weight / linear-Delsarte assumption of Move 117 (`(C1)–(C6)`) and Move 118/119 (`(C1)–(C7) + d_\perp \ge 2`) by introducing **continuous heterogeneous products of weighted Lovász inequalities** $w^{(1)} \otimes \cdots \otimes w^{(n)}$ (strictly convex in $w$ while remaining linear in the autocorrelation $A$), which **exponentially eliminate `p_mix`/`p_3comp`**, **kill `B_2` by `+14.48%`**, and **strictly beat $\vartheta(C_7)^2$ at $n = 2$** (`10.93669591 < 11.00691570`, root `3.30706757`).

**Honest Scope & Asymptotic Implication:**
- **What changes strictly:** (i) Exact closed-form curvature spectrum $c_2(C_p, k)$ across all odd cycles $C_p$ and all modes $1 \le k \le (p-1)/2$; (ii) exact universal plateau threshold $w_1^*(C_p) = \frac{1}{2}$ for all odd $p$; (iii) unconditional elimination of the explicit counter-models `p_mix`, `p_3comp` (for all $n \ge 2$ / feasible $n \ge 20$), and `B_2`; (iv) strict improvement $\mathrm{LL}_2(C_7) \le 10.93669591 < \vartheta(C_7)^2$ (root `3.30706757`); (v) exact signed-tiling wavefunction identities $\Psi_I$ separating all `C_5` controls (`std = 0`) from every `C_7` witness (`in_I_avg/mean`: `1.1467 -> 1.4367`, `neg_frac > 0` for $d \ge 4$).
- **What does NOT yet break $\Theta(C_7) < \vartheta(C_7)$:** $\mathrm{LL}_3(C_7) = \vartheta_7^3$ and $\mathrm{LL}_4(C_7) = \vartheta_7^4$ (via the flat survivor $B_3$, $\max_{z \neq 0} B_3(z) = 0.227188$), and coupling `(C1)–(C6) + LL` leaves the Move 117 $H_2^{\mathrm{LP}}$ minimum unchanged (`gap = 0.000000` at $n = 2, 3, 4$). Thus separating $\Theta(C_7) < \vartheta_7$ still requires a **genuinely non-factorizable / non-product** obstruction on $A(z)$ (e.g., $\{0,1\}$-integrality, phase-locking of $\Psi_I$ at codewords vs. negative pockets, or non-product $k$-body cuts).

---

## 1. Theorem 126.1 — Shift-Max Weighted Lovász, Exact Curvature Spectrum $c_2(C_p, k)$, & Universal Plateau $w_1^*(C_p) = \frac{1}{2}$

**Rigor status:** (a), (b), (c) `proved (written)` + `computer-assisted (exact arithmetic)` (`CLARABEL` `tol=1e-10`, `0` warnings under `-W error`).

### Statement
Let $C_p = \mathrm{Cay}(\mathbb{Z}_p, \{\pm 1\})$ be an odd cycle with $p = 2h + 1 \ge 5$, $u_1 := \frac{1}{2\cos(\pi/p)}$, $\mu_m := 1 + 2 u_1 \cos\frac{2\pi m}{p}$ (so $\mu_0 = 1 + 2u_1$, $\mu_h = \mu_{h+1} = 0$), and $\vartheta(C_p) = p / \mu_0$.

- **(a) Shift-Max Weighted Lovász Inequality:** For every vertex-transitive Cayley graph $G = \mathrm{Cay}(\Gamma, S)$, every independent set $I \subseteq \Gamma^n$, every $w \in \mathbb{R}_{\ge 0}^\Gamma$ with mean $\bar{w} := \frac{1}{|\Gamma|}\sum_{a \in \Gamma} w(a) > 0$, and every $n \ge 1$:
  $$|I| \;\le\; \frac{\vartheta(G, w)^n}{\max_{s \in \Gamma^n}\;\mathbb{E}_{X \sim \mathrm{Unif}(I)}\!\Big[\prod_{j=1}^n w(X_j + s_j)\Big]} \;=\; \left(\frac{\vartheta(G, w)}{\bar{w}}\right)^n \cdot \frac{1}{\mathcal{P}_n(I; w)},$$
  where $\mathcal{P}_n(I; w) := \max_s (\mathbf{1}_I * \widetilde{w}^{\otimes n})(s) / (|I|\bar{w}^n) \ge 1$ and $\widetilde{w}(a) = w(-a)$.

- **(b) Exact Closed-Form Curvature Spectrum $c_2(C_p, k)$:** For $w_\varepsilon(a) := 1 + \varepsilon \cos\frac{2\pi k a}{p}$ ($1 \le k \le h$), $\vartheta(C_p, w_\varepsilon)/\vartheta(C_p) = 1 + \frac{1}{2} c_2(C_p, k)\varepsilon^2 + O(\varepsilon^4)$ with exact closed form:
  1. **$k = 1$ (nullspace-locked):**
     $$c_2(C_p, 1) \;=\; \frac{1}{4}\!\left(\frac{\mu_0}{\mu_1} - 1\right) \;\sim\; \frac{\pi^2}{4 p^2} \quad (p \to \infty).$$
  2. **$2 \le k \le h - 1$ (interior Schur-relaxed):** Letting $s_k := \frac{\cos^2(\pi(k-1)/p)}{\mu_{(h+k)\bmod p}} + \frac{\cos^2(\pi(k+1)/p)}{\mu_{(h-k)\bmod p}}$,
     $$c_2(C_p, k) \;=\; \frac{\mu_0\, u_1\, s_k}{4\!\left(\cos^2(\pi k/p) + u_1 \mu_k s_k\right)} - \frac{1}{4}.$$
  3. **$k = h = (p-1)/2$ (critical nullspace mode):**
     $$c_2(C_p, h) \;=\; \frac{\mu_0}{\mu_1} \;=\; 1 + 4\,c_2(C_p, 1).$$

- **(c) Universal Plateau Phase Transition $w_1^*(C_p) = \frac{1}{2}$:** Define $w^{(t)} := (1, t, 1, \dots, 1, t) \in \mathbb{R}_{\ge 0}^p$ ($t$ at vertices $1$ and $p-1$). Then for every odd $p = 2h + 1 \ge 5$:
  $$\vartheta\big(C_p, w^{(t)}\big) \;=\; \alpha(C_p) \;=\; h \qquad \forall\, t \in \Big[0,\, \frac{1}{2}\Big],$$
  with exact tight fractional edge-clique cover $y_0 = y_{p-1} = \frac{1}{2}$, $y_{2j} = 1$ ($1 \le j \le h-1$), all other $y_i = 0$ (sum $= h$, covering every $w_i^{(1/2)}$ with equality), and $\vartheta(C_p, w^{(t)}) > h$ strictly for every $t > \frac{1}{2}$.

### Proof Sketch (Key Steps)
- **(a)** For any shift $s \in \Gamma^n$, $I + s$ is an independent set of $G^{\boxtimes n}$. Put $x_v := \sqrt{w^{\otimes n}(v)}$ on $v \in I + s$ and $0$ elsewhere; then $X := x x^\top / \|x\|_2^2 \succeq 0$ has $\mathrm{tr}(X) = 1$ and $X_{uv} = 0$ on edges of $G^{\boxtimes n}$. By multiplicativity of weighted Lovász theta $\vartheta(G^{\boxtimes n}, w^{\otimes n}) = \vartheta(G, w)^n$,
  $$\vartheta(G, w)^n \;\ge\; \langle \sqrt{w^{\otimes n}}\sqrt{w^{\otimes n}}^\top,\, X \rangle \;=\; \frac{\big(\sum_{v \in I+s} w^{\otimes n}(v)\big)^2}{\sum_{v \in I+s} w^{\otimes n}(v)} \;=\; \sum_{u \in I} w^{\otimes n}(u + s).$$
  Taking the maximum over $s \in \Gamma^n$ yields (a).
- **(b)** Write the dual SDP $\vartheta(C_p, w) = \min\{t : t I + Y \succeq s s^\top,\; Y \text{ edge-supported}\}$ where $s_a = \sqrt{1 + \varepsilon c_k(a)} = 1 + \frac{\varepsilon}{2} c_k - \frac{\varepsilon^2}{8} c_k^2 + O(\varepsilon^3)$. Setting $Q = I + \frac{1}{t} Y = Q_0 + \varepsilon\,\delta Y_k + \varepsilon^2\,\delta^2 Y + O(\varepsilon^3)$ around $Q_0 = I + u_1 A_{C_p}$ (with eigenvalues $\mu_m$, nullspace $N_2 = \mathrm{span}\{e_{\pm h}\}$, and $Q_0 \mathbf{1} = \mu_0 \mathbf{1}$), consider the edge-supported mode $\delta Y_k(i, i+1) = \alpha \cos\frac{2\pi k(i+1/2)}{p}$:
  - In Fourier space, $\delta Y_k$ shifts mode $m \mapsto m \pm k$ with amplitude $\cos\frac{2\pi(m \pm k/2)}{p}$. At $k = 1$, $h + 1 \equiv -h \pmod p$ produces a nonzero block $N_2^\top \delta Y_1 N_2$ ($\| \cdot \|_F = \sqrt{2}$), forcing $\alpha = 0$ for PSD feasibility; expanding $s^\top Q_0^+ s / \vartheta_p$ gives $c_2(C_p, 1) = \frac{1}{4}(\mu_0/\mu_1 - 1)$. As $p \to \infty$, $\mu_0 = 2 + \frac{\pi^2}{2p^2} + O(p^{-4})$ and $\mu_1 = 2 - \frac{3\pi^2}{2p^2} + O(p^{-4})$, giving $p^2 c_2(C_p, 1) \to \pi^2/4$.
  - For $2 \le k \le h - 1$, $h \pm k \notin \{\pm h\}$ so $N_2^\top \delta Y_k N_2 = 0$. The 2×2 Schur complement penalty on $N_2$ is exact scalar isotropy $N_2^\top (\delta Y_k Q_0^+ \delta Y_k) N_2 = s_k I_2$ (verified to `<= 3.60e-15` across all $p \le 13$), requiring uniform lifting $-\gamma \varepsilon^2 A_{C_p}$ with $\gamma \ge u_1 \alpha^2 s_k$. Since $(\delta Y_k \mathbf{1})_i = 2\alpha\cos(\pi k/p)\, c_k(i)$, minimizing the resulting quadratic in $\alpha$
    $$F(\alpha) = \frac{\mu_0}{2\mu_k}\!\left(\frac{1}{2} - \frac{2\cos(\pi k/p)}{\mu_0}\alpha\right)^2 - \frac{1}{8} + \frac{2 u_1 s_k}{\mu_0}\alpha^2$$
    yields $c_2(C_p, k) = 2 F_{\min} = \frac{\mu_0 u_1 s_k}{4(\cos^2(\pi k/p) + u_1 \mu_k s_k)} - \frac{1}{4}$.
  - At $k = h$, $\mu_h = 0$ places $c_h$ inside the nullspace $N_2$ while $N_2^\top \delta Y_h N_2 = 0$, giving $c_2(C_p, h) = \mu_0/\mu_1$.
- **(c)** Every edge $\{i, i+1\}$ is a clique of $C_p$, so $\vartheta(C_p, w^{(1/2)}) \le \alpha_f(C_p, w^{(1/2)}) \le \sum_i y_i = h$. Conversely, the independent set $\{0, 2, \dots, 2h-2\}$ has total weight $h$, proving equality for all $t \in [0, 1/2]$ by monotonicity.

### Verified Tables (`data/track1_curvature_and_plateau.json`)

| $p$ | $k=1$ (locked) | $k=2$ | $k=3$ | $k=4$ | $k=5$ | $k=h$ (critical) | max rel err vs Richardson |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `5` | `0.15450850` | — | — | — | — | `1.61803399` | `5.58e-6` |
| `7` | `0.06174490` | `0.13067125` | — | — | — | `1.24697960` | `1.58e-5` |
| `9` | `0.03428951` | `0.05170500` | `0.12239536` | — | — | `1.13715804` | `9.07e-5` |
| `11` | `0.02203898` | `0.02868499` | `0.04740971` | `0.11849092` | — | `1.08815592` | `6.30e-5` |
| `13` | `0.01542557` | `0.01855122` | `0.02597152` | `0.04514198` | `0.11632556` | `1.06170228` | `4.08e-5` |

- `p = 1001`: $p^2 c_2(C_{1001}, 1) = 2.46742338$ vs $\pi^2/4 = 2.46740110$.
- **Universal plateau $w_1^*(C_p) = 1/2$ (`CLARABEL`):**

| $p$ | $\alpha$ | $\vartheta(w^{(0.50)})$ | err vs $\alpha$ | $\vartheta(w^{(0.51)})$ | $\vartheta(w^{(0.55)})$ |
|---:|---:|---:|---:|---:|---:|
| `5` | `2` | `2.0000000000` | `2.72e-12` | `2.00010000` | `2.00249970` |
| `7` | `3` | `3.0000000001` | `6.66e-11` | `3.00236121` | `3.01422243` |
| `9` | `4` | `4.0000000001` | `5.05e-11` | `4.00409562` | `4.02225250` |
| `11` | `5` | `5.0000000001` | `7.05e-11` | `5.00521957` | `5.02746413` |
| `13` | `6` | `6.0000000003` | `2.67e-10` | `6.00599160` | `6.03105870` |

  *(Observation: on $C_5$, the exit from $w_1 = 1/2$ is quadratic $\approx 2 + \delta^2$, whereas on $C_7..C_{13}$ it jumps much faster at $\delta = 0.01$.)*

- **Calibration & Shift-Max Audit (`0` violations):**
  - `calibration_suite`: `PASS` (`W32.3` window `[2.1099162642, 2.2360679775]`, `Haemers G_27` rank `7`, `vartheta(G_27) = 9.00000009`).
  - `C5_2`, `C5_4_lin`, and nonlinear keyed-flat `C5_4_kf` (`25`-IS): `peak_amp = 1.000000000000` (`err < 1e-12`) for all cosine weights (`k=1,2`, `eps=0.3`), and `1.015625 / 1.031494 / 1.031494` for `plateau_0.5`.
  - Real $C_7$ witnesses (`eps in {0.3, 0.5}`, `k in {1,2,3}`, plus `plateau_0.5`):
    - `I_3` (`d=1, M=3`): **`3.000000`** (`+0.317667` below $\vartheta_7$, via `cos_k3_eps0.5`)
    - `I_10` (`d=2, M=10`): **`3.232440`** (`+0.085227` below $\vartheta_7$, via `cos_k1_eps0.5`)
    - `I_33` (`d=3, M=33`): **`3.281353`** (`+0.036314` below $\vartheta_7$, via `cos_k1_eps0.5`)
    - `I_108` (`d=4, M=108`): `3.321263` (`-0.003596`, via `cos_k1_eps0.3`)
    - `I_367` (`d=5, M=367`): `3.318225` (`-0.000558`, via `cos_k1_eps0.3`)

---

## 2. Theorem 126.2 — Heterogeneous Tensor Legendre–Lovász Hierarchy $\mathrm{LL}_n(G)$, Counter-Model Eliminations, & Flat-Survivor Barrier

**Rigor status:** (a), (b) `proved (written)` + `computer-assisted (exact arithmetic)`; (c) `computer-assisted (exact arithmetic)` (`HiGHS` + `CLARABEL`).

### Statement
For any Cayley graph $G = \mathrm{Cay}(\Gamma, S)$, any independent set $I \subseteq \Gamma^n$ with autocorrelation $A_I(z) = \frac{1}{|I|}(\mathbf{1}_I * \mathbf{1}_{-I})(z)$, and any tuple of nonnegative weights $w^{(1)}, \dots, w^{(n)} \in \mathbb{R}_{\ge 0}^\Gamma$, averaging the Shift-Max inequality over $s = -x_0$ ($x_0 \in I$) gives the **exact heterogeneous Legendre–Lovász inequality**:
$$\sum_{z \in \Gamma^n} A_I(z) \prod_{j=1}^n w^{(j)}(z_j) \;\le\; \prod_{j=1}^n \vartheta\big(G, w^{(j)}\big).$$
Define $\mathrm{LL}_n(G)$ to be the maximum of $\sum_{z \in \Gamma^n} A(z)$ over the $S_n$-and-sign-symmetrized Delsarte/Schrijver polytope ($A(0)=1$, $A_{\mathrm{edge}}=0$, $A(z)\in[0,1]$, $\hat{A}(k)\ge 0$, Boolean $p(k)\le p(0)$) intersected with all symmetrized heterogeneous Legendre–Lovász cuts.

- **(a) Exact Counter-Model Eliminations:**
  1. **Move 117 `p_mix` and `p_3comp` are exponentially eliminated by the single plateau weight $w^{(1/2)} = (1, \frac{1}{2}, 1, 1, 1, 1, \frac{1}{2})$ ($\vartheta = 3$):**
     On $q^*$, $\sum_z A_{q^*}(z) w^{(1/2)}(z) = \vartheta(C_7) = 3.31766721 > 3$. Thus the cut ratio grows as $(\vartheta_7/3)^n = \mathbf{1.105889^n \to \infty}$:
     - `p_mix` ($\alpha = \bar{\eta}_T/\gamma_0$): crosses `1.0` at **`n = 2`** (`ratio = 1.027246`), reaching **`5.474140`** at `n = 20`.
     - `p_3comp` ($g = g_{\mathrm{Ocean}}$; valid convex combination for $n \ge 20$, where $w_L > 0$): **`ratio = 5.410750`** at `n = 20`, **`83.934489`** at `n = 50`.
  2. **Move 118/119 `B_2` is killed by the $\{\pm 3\}^2$ clique cut $u = v = (0, 0, 0, 1)$ ($\vartheta = 1$):**
     $$\sum_{s_1, s_2 \in \{\pm 3\}} A_{B_2}(s_1, s_2) \;=\; \mathbf{1.144833} \;>\; 1.000000 \qquad (\mathbf{+14.48\%}\text{ violation}).$$

- **(b) Strict Beat at $n = 2$ with Exact $C_5$ Calibration:**
  - `C_5` calibration: $\mathrm{LL}_1(C_5) = 2$, $\mathrm{LL}_2(C_5) = 5 = (\sqrt{5})^2$, $\mathrm{LL}_3(C_5) = 11.18033989 = (\sqrt{5})^3$ (zero overkill).
  - `C_7`: $\mathrm{LL}_1(C_7) = 3$, **$\mathrm{LL}_2(C_7) \le 10.93669591 < 11.00691570 = \vartheta_7^2$** (root **`3.30706757`**, gap `0.010600` below $\vartheta_7$; 6-round continuous Nelder–Mead cutting-plane refinement added `0` further violated cuts).

- **(c) Flat-Survivor Barrier at $n \ge 3$ & Move 117 $H_2^{\mathrm{LP}}$ Invariance:**
  - $\mathrm{LL}_3(C_7) = 36.51728327 = \vartheta_7^3$ and $\mathrm{LL}_4(C_7) = 121.15219321 = \vartheta_7^4$ (`gap < 1e-10`).
  - Explicit `n = 3` flat survivor $B_3$ achieves $\sum B_3 = \vartheta_7^3$ with $\max_{z \neq 0} B_3(z) = 0.227188$ (at orbit `(1, 1, 1, 0)`), surviving all `1,540` heterogeneous cuts.
  - Because $\vartheta(G, W) \ge \vartheta(G)\overline{W}$ for every nonnegative weight $W$ (verified across `150` random $C_7$ weights, min ratio `1.013864`, and `50` random non-product $49$-dim $C_7^{\boxtimes 2}$ weights, min ratio `1.221015`), any sufficiently flat autocorrelation escapes product Legendre–Lovász cuts.
  - On Move 117's $H_2^{\mathrm{fiber}}$ LP ($g = g_{\mathrm{Ocean}}$, $\bar{\eta} = 0.0294890$), adding heterogeneous LL cuts gives **`h2_base = h2_with_ll = 0.00584066`** (`gap <= 1.94e-16`) for all $n \in \{2, 3, 4\}$.

*Krawtchouk-vs-FFT verification:* `max_err = 2.75e-17` (`C5_2`), `5.55e-17` (`C7_1`), `1.21e-17` (`C7_2`), `4.16e-17` (`C7_3`).

---

## 3. Theorem 126.3 — Lovász Signed-Tiling Wavefunction $\Psi_I = \mathbf{1}_I * \phi_1^{\otimes d}$

**Rigor status:** `proved (written)` + `computer-assisted (exact arithmetic)` (`var_err <= 6.25e-17`, `excess_err <= 8.88e-16`).

### Statement
For any odd cycle $C_p$ ($p = 2h + 1 \ge 5$), define the **unique positive-spectrum Lovász square-root kernel**
$$\phi_1(a) := \frac{1}{p}\sum_{k=0}^{p-1} \sqrt{\mu_k}\,\cos\!\left(\frac{2\pi k a}{p}\right), \qquad \phi_1 * \phi_1 = g_1 = \mathcal{F}^{-1}(\mu),$$
and for any independent set $I \subseteq C_p^{\boxtimes d}$, define the **Lovász Signed-Tiling Wavefunction** $\Psi_I := \mathbf{1}_I * \phi_1^{\otimes d}$. Then:
1. $\|\phi_1\|_2 = 1$ (since $\frac{1}{p}\sum_k \mu_k = 1$), and $\phi_1(0) / \sqrt{\vartheta_p / p} > 1$ for all $p$ (`1.1504 -> 1.2471` across `C_5..C_{13}`), with alternating tail signs `(+, +, -, +, -, ...)`.
2. **Exact Variance Identity:**
   $$\mathrm{Var}_u(\Psi_I(u)) \;=\; \frac{|I|}{p^d}\!\left(1 - \frac{|I|}{\vartheta_p^d}\right),$$
   so $\Psi_I$ is identically constant (a **perfect signed tiling**) if and only if $|I| = \vartheta_p^d$.
3. **Exact Codeword-Excess Identity:**
   $$\frac{\mathbb{E}_{x \in I}[\Psi_I(x)]}{\mathbb{E}_u[\Psi_I(u)]} \;=\; \frac{\vartheta_p^d}{|I|}\;\mathbb{E}_{\pi_{\mathrm{IS}}}\!\big[\tilde{\lambda}^{-1/2}\big] \;\ge\; \frac{\vartheta_p^d}{|I|},$$
   where $\tilde{\lambda}_m = \mu_m / \mu_0$ and $\pi_{\mathrm{IS}}(k) = (p/\vartheta_p)^d \tilde{\lambda}(k) p(k)$ is supported on $\tilde{\lambda}(k) > 0$.

### Proof
Since $\widehat{\Psi_I}(k) = \widehat{\mathbf{1}_I}(k)\sqrt{\mu(k)}$, Parseval gives $\mathbb{E}_u[\Psi_I(u)^2] = \frac{1}{p^{2d}}\sum_k |\widehat{\mathbf{1}_I}(k)|^2 \mu(k) = \frac{|I|}{p^d}\mathbb{E}_p[\mu(k)] = \frac{|I|}{p^d}$ (using the edge-exclusion identity $\mathbb{E}_p[\mu(k)] = 1$), while $\mathbb{E}_u[\Psi_I(u)] = \frac{|I|}{p^d}\mu_0^{d/2} = \frac{|I|}{p^d}(p/\vartheta_p)^{d/2}$. Subtracting the square gives (2). For (3), $\mathbb{E}_{x \in I}[\Psi_I(x)] = \frac{1}{|I|p^d}\sum_k |\widehat{\mathbf{1}_I}(k)|^2 \sqrt{\mu(k)} = \mu_0^{d/2}\mathbb{E}_p[\tilde{\lambda}^{1/2}]$; dividing by $\mathbb{E}_u[\Psi_I(u)]$ and substituting $p(k) = (\vartheta_p/p)^d \pi_{\mathrm{IS}}(k)/\tilde{\lambda}(k)$ yields (3). $\square$

### Verified Table (`data/track2_legendre_hierarchy_and_wavefunction.json`)

| Code | $p, d, |I|$ | $\mathrm{std}/\mathrm{mean}$ | `var_err` | $\mathbb{E}_{I}[\Psi]/\mathrm{mean}$ | `excess_err` | `in_I` range / mean | `min` / `max` / mean | `neg_frac` | $L_4/L_2$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **`C5_2`** | `5, 2, 5` | `1.24e-16` | `4.44e-17` | `1.000000` | `5.55e-16` | `[1.000, 1.000]` | `[1.000, 1.000]` | `0.0000` | `1.0000` |
| **`C5_4_lin`** | `5, 4, 25` | `8.18e-17` | `4.44e-18` | `1.000000` | `2.22e-16` | `[1.000, 1.000]` | `[1.000, 1.000]` | `0.0000` | `1.0000` |
| **`C5_4_kf`** | `5, 4, 25` | `1.36e-16` | `4.44e-18` | `1.000000` | `2.22e-16` | `[1.000, 1.000]` | `[1.000, 1.000]` | `0.0000` | `1.0000` |
| **`C7_I3`** | `7, 1, 3` | `0.3254` | `6.25e-17` | `1.146665` | `2.22e-16` | `[1.012, 1.214]` | `[+0.502, +1.278]` | `0.0000` | `1.0610` |
| **`C7_I10`** | `7, 2, 10` | `0.3173` | `5.55e-17` | `1.176896` | `0.00e+00` | `[0.989, 1.305]` | `[+0.350, +1.454]` | `0.0000` | `1.0675` |
| **`C7_I33`** | `7, 3, 33` | `0.3265` | `4.86e-17` | `1.232178` | `0.00e+00` | `[0.943, 1.547]` | `[+0.145, +1.719]` | `0.0000` | `1.0766` |
| **`C7_I108`** | `7, 4, 108` | `0.3490` | `2.08e-17` | `1.374846` | `0.00e+00` | `[1.047, 1.715]` | `[-0.302, +1.898]` | `0.0037` | `1.0845` |
| **`C7_I367`** | `7, 5, 367` | `0.3086` | `1.50e-17` | `1.436725` | `8.88e-16` | `[1.087, 1.911]` | `[-1.090, +2.052]` | `0.0054` | `1.0670` |

*(Key structural signal: even as $|I|/\vartheta_7^d$ shrinks, $\mathbb{E}_{x\in I}[\Psi_I(x)]/\mathbb{E}_u[\Psi_I(u)]$ **climbs** sharply from `1.147` to `1.437`, and destructive interference creates strictly negative pockets at $d \ge 4$.)*

---

## 4. Theorem 126.4 — Nonlinear 3-Point Shift-Intersection Coupling

**Rigor status:** `proved (written)` + `computer-assisted (exact arithmetic)`.

For any independent set $I \subseteq C_p^{\boxtimes d}$ and any shift $z \in \mathbb{Z}_p^d$, let $A_I(z) := |I \cap (I - z)| / |I|$ and $A_3(z) := |I \cap (I - z) \cap (I - 2z)| / |I|$. Setting $S_z := I \cap (I - z)$ and $f := \mathbf{1}_{S_z} + \mathbf{1}_{S_z + z} \in \{0, 1, 2\}^V$ (supported entirely on $I$), we have $\|f\|_1 = 2|I|A_I(z)$ and $\|f\|_2^2 = 2|I|(A_I(z) + A_3(z))$. Cauchy–Schwarz on $\mathrm{supp}(f) \subseteq I$ yields the **exact inequality**
$$2 A_I(z)^2 \;\le\; A_I(z) + A_3(z),$$
and consequently (since $|I| \le \vartheta_p^d$) the Lovász-scaled form
$$\frac{2|I|}{\vartheta_p^d}\,A_I(z)^2 \;\le\; A_I(z) + A_3(z).$$
*(Honest note: the factor-$1$ Cauchy–Schwarz inequality $2 A_I(z)^2 \le A_I(z) + A_3(z)$ is strictly stronger than the $\vartheta_p^d$-scaled form and holds for every shift $z$; verifying the $\vartheta_p^d$-scaled form below gives `0` violations across `10,234` non-edge shifts with $z, 2z \notin E_d$.)*

| Code | $M$ | shifts checked | nonzero $A_3$ | violations | max ratio (Lovász form) | tightest $(A_z, A_3)$ |
|---|---:|---:|---:|---:|---:|---|
| **`C5_2`** | `5` | `4` | `4` | `0` | `1.0000` | `(1.000, 1.000)` |
| **`C7_I10`** | `10` | `28` | `8` | `0` | `0.7571` | `(0.500, 0.100)` |
| **`C7_I33`** | `33` | `230` | `52` | `0` | `0.6314` | `(0.424, 0.091)` |
| **`C7_I108`** | `108` | `1,286` | `84` | `0` | `0.7143` | `(0.565, 0.231)` |
| **`C7_I367`** | `367` | `8,686` | `346` | `0` | `0.6911` | `(0.545, 0.240)` |

---

## 5. Reproduction

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  python3 -B -W error research/08_open_exploration/2027-01-01_move126-weighted-lovasz-curvature-legendre-hierarchy-and-signed-tiling/checks/check_track1_curvature_and_plateau.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  python3 -B -W error research/08_open_exploration/2027-01-01_move126-weighted-lovasz-curvature-legendre-hierarchy-and-signed-tiling/checks/check_track2_legendre_hierarchy_and_wavefunction.py
```

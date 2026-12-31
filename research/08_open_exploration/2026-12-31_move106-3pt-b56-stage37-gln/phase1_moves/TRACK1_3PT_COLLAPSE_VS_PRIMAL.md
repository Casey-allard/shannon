# Track 1 — `S1 <-> S6` (`Track M`) All-$d$ 3-/4-Point Collapse Theorems vs. Primal $p \ge 0$ Realizability

**Campaign:** Move 106 (`2026-12-31_move106-3pt-b56-stage37-gln`) · **Milestone:** 1 (`M1`) · **Seams:** `S1` (Upper, $\Theta < \vartheta$) $\leftrightarrow$ `S6` (`Track M`)  
**Source Baseline:** `c0437acb564ddc4ce5770a012333e9004f415705` (`origin/main`)  
**Builds on:** [`TRACK1_MULTILAYER_PRIMAL_3PT.md`](../../2026-12-31_move105-multilayer-3pt-b56-unpinned/phase1_moves/TRACK1_MULTILAYER_PRIMAL_3PT.md), [`S6_TRACKM_EQUIVALENCE.md`](../../2026-12-31_move102-cross-seam-resolutions/phase1_moves/S6_TRACKM_EQUIVALENCE.md), [`S5(a)` README](../../2026-12-27_s5a-coupled-theta3-m0bar-all-d-proof/README.md), [`TRACIAL.md`](../../2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/TRACIAL.md)  
**Curated Data:** [`data/track1_3pt_primal.json`](../data/track1_3pt_primal.json) · **Standalone Verifier:** [`checks/check_track1_3pt_primal.py`](../checks/check_track1_3pt_primal.py) (`PASS`, `-W error`, single-threaded)

---

## 1. Executive Verdict & Prior-Art Lookup (`AGENTS.md` Rule 2)

- **Prior-Art Hits & Broken Closed Assumptions:**
  - *Prior art:* Move 105 `TRACK1_MULTILAYER_PRIMAL_3PT.md` (`3pt S3-DNN` kills $r_{\mathrm{Lov}}^{\otimes d}$ for $\varepsilon \le 0.30$ yet collapses on $L_{u_1}^{\otimes d}$ via a rank-3 matrix and drifts upward on $Q_7^2: 3.00 \to 3.2045$ and $C_5^3: 10.9624 > 10.7295$); `S5(a)` (`m0bar_all_d_cert.json`, Boolean two-sided $M_{\bar{0}}(\beta) \succ 0$ on $1+N$ matrices); `TRACIAL.md` (6-block Move 95 collapse); `TRACK2_POSTERIOR_CROSS_AXIS.md` ($C_5$ `RADIUS` trees at $z_5$).
  - *Broken assumption:* Move 105 left open whether `3pt S3-DNN` on proportional-rank $(M_{d,k})_{\mathrm{sym}}$ collapses asymptotically to $\vartheta_7^d$ for $\theta \in (0, 1)$, and whether adding 4-point nonnegativity / $F_z \succeq 0$ / RLT / mixed-shell constraints stops $(\pm 1, \ge 2)$ drift.
- **Decisive Outcome (Part 1b Proved + Part 1a Obstructions & Falsifications):**
  1. **Theorem 1b-1 (`proved (written proof)` + `SymPy` + `CLARABEL`):** The shift-reduced `S5(a)` 3-point matrix $\tilde{M}_d(\beta_7) \in \mathbb{R}^{7^d \times 7^d}$ satisfies **every** axiom of `3pt S3-DNN` ($M \ge 0$, $M \succeq 0$, $S_3$-symmetry, $\mathbf{1}^\top M \mathbf{1} = 1$, $\mathrm{Tr}(M) = R(0)$, plus $B_d \rtimes S_d$-invariance, `Bispectral 2x2 Schur`, Bochner $\widehat{R} \ge 0$, and $p$-RLT $M(0,0) \ge R(0)^2$ verified for $d=1..40$ and asymptotically) for **all $d \ge 1$**, vanishes on $\{0, \pm 1\}^d \setminus \{0\}$, and achieves $\langle (M_{d,k})_{\mathrm{sym}}, \tilde{M}_d\mathbf{1}\rangle^{-1} = \tilde{R}_d(0)^{-1} = \beta_7 \vartheta_7^d(1 - O((7/\vartheta_7^2)^d))$ for **all** $k \in \{0, \dots, d\}$. Thus $\lim_{d\to\infty} (\Psi_{d, \lfloor\theta d\rfloor}^{\mathrm{3pt}}(C_7))^{1/d} = \vartheta_7$ for **all $\theta \in [0, 1]$**, permanently closing `3pt S3-DNN` on `Track M`.
  2. **Theorem 1b-2 (`proved (written proof)` + `CLARABEL`):** Upgrading to **4-point $S_4$-DNN (`4pt Fz>>0`)** ($M_4 \ge 0$, $S_4$-symmetry, slice localizers $F_z(a,b) = M_4(z,a,b) \succeq 0$ for all $z$, $M_3 = \sum_z F_z$, $\mathrm{Tr}(M_3) = R(0)$) **still collapses to $\vartheta_7$ for all $\theta \in [0, 1]$** via $\beta'_7 := \beta_7^2 = 1/c^2 \approx 0.349292$ ($\tilde{R}_{4,d}(0)^{-1} \ge \beta_7^2 \vartheta_7^d(1 - o(1))$). Moreover, optimal `4pt Fz>>0` on `C_5^3` (`wick` `CLARABEL`) already drifts upward (`Q_5^3 = 10.4404 > 10.0`, `M_{3,1} = 10.7337 > 10.7295`).
  3. **Part (1a) Implication:** We pinpoint the exact non-realizability obstructions of $M^*$ (Fourier triple-amplitude excess $|\widehat{M}^*|^2 > \widehat{R}_1\widehat{R}_2\widehat{R}_3$) and $\tilde{M}_d$ (norm-vs-cube gap $\sum M^2 < \sum R^3$ and non-0/1 support $\{0\}\cup W$), and show that low-order RLT, marginal IS projections, mixed-shell $(\pm 1, \ge 2)$ penalties (falsified directly by `C_7^2` `I_{10}` having `52.0%` mass on `(0,1,1)` and `C_5^4` KF having `57.6%` on $(\pm 1, \ge 2)$), and $H \ge -\ln R(0)$ either fail calibration controls or are already satisfied by $\tilde{M}_d$/$\tilde{M}_{4,d}$.

---

## 2. Part (1b) — Exact All-$d$ Collapse Theorems (`3pt S3-DNN` and `4pt Fz>>0`)

Let $q \in \{5, 7\}$, $m = (q-1)/2$, $\alpha_1 = \vartheta_q/q$, $s_1(0) = 1$, $s_1(\pm 1) = 0$, $s_1(u) = \frac{\cos(\pi/q) + \cos(2\pi m u / q)}{1 + \cos(\pi/q)}$ ($u \notin \{0, \pm 1\}$), $g_1(u) = 1 - (s_1(u) - \delta_0(u))/\alpha_1$, $c = 1 - \min_u g_1(u)$, and $\beta_q = 1/c$ ($\beta_7 = \frac{-2-2\rho+3\rho^2}{7} \approx 0.591009048506$, $\beta_5 = \frac{2+\phi}{5} \approx 0.723606797750$, where $\rho = 2\cos(\pi/7)$ and $\phi = 2\cos(\pi/5)$). On $\mathbb{Z}_q^d$ ($N = q^d$), define:
$$g_d(u) := \prod_{j=1}^d g_1(u_j), \qquad s_d(u) := \delta_0(u) + \alpha_1^d\big(1 - g_d(u)\big), \qquad \tilde{s}_u := \frac{s_d(u) - \delta_0(u)}{\alpha_1^d} = (1 - \delta_0(u))(1 - g_d(u)).$$
Recall from `S5(a)` (verified in exact $\mathbb{Q}(\rho)/\mathbb{Q}(\phi)$ via `SymPy` and stdlib `Fraction`): $|g_1(v)| \le 1$ for all $v$, $T_1 := \sum_v g_1(v) = \alpha_1^{-1}$, and the unnormalized DFT of $s_d$ satisfies $\hat{s}_d(0) = N\alpha_1^d = \vartheta_q^d$ and $\hat{s}_d(k) = 1 - \prod_{j=1}^d (\alpha_1 \hat{g}_1(k_j))$ ($k \neq 0$), where $\alpha_1\hat{g}_1(v) \in \{1, \mu_q\}$ with $\mu_7 = -3 + 3\rho - \rho^2 \approx -0.841166 \in (-1, 0)$ and $\mu_5 = \phi - 2 \approx -0.381966 \in (-1, 0)$. Hence $R_d := (s_d(a-b)) - \alpha_1^d J_N$ satisfies $\hat{R}_d(0) = 0$ and $\hat{R}_d(k) \in [0, 1 + |\mu_q|]$ for all $k \neq 0$, so **$R_d \succeq 0$ for all $d \ge 1$**.

### 2.1 Theorem 1b-1 (All-$d$ `3pt S3-DNN` Collapse on `Track M`, `proved (written proof)`)

For any $\beta \in (0, \beta_q]$ (taking $\beta = \beta_q$), set $x_0 := \beta \alpha_1^d$, $p_0 := x_0$, $p_u := \beta x_0 s_d(u)$ ($u \neq 0$), and define $M_d \in \mathbb{R}^{N \times N}$ by:
$$M_d(0,0) = x_0, \qquad M_d(0,a) = M_d(a,0) = M_d(a,a) = p_a\;(a \neq 0), \qquad M_d(a,b) = \beta^3 s_d(a)s_d(b)s_d(a-b)\;(a \neq b \neq 0).$$
Let $\Sigma_d := \mathbf{1}^\top M_d \mathbf{1}$ and $\tilde{M}_d := M_d / \Sigma_d$, $\tilde{R}_d := \tilde{M}_d \mathbf{1}$. Then for **all $d \ge 1$**:
1. **Full `3pt S3-DNN` feasibility:** $\tilde{M}_d \ge 0$, $\tilde{M}_d \succeq 0$, $\tilde{M}_d$ is $S_3$-symmetric ($\tilde{M}_d(a,b) = \tilde{M}_d(b,a) = \tilde{M}_d(-a, b-a)$) and $B_d \rtimes S_d$-invariant, $\mathbf{1}^\top \tilde{M}_d \mathbf{1} = 1$, and $\mathrm{Tr}(\tilde{M}_d) = \tilde{R}_d(0)$ (hence `Bispectral 2x2 Schur` holds automatically).
2. **All-$\theta$ edge-zero annihilation:** $\tilde{R}_d(a) = 0$ identically for all $a \in \{0, \pm 1\}^d \setminus \{0\}$, so $\langle (M_{d,k})_{\mathrm{sym}}, \tilde{R}_d \rangle = \tilde{R}_d(0)$ for **every** $k \in \{0, \dots, d\}$.
3. **Asymptotic collapse to $\vartheta_q^d$:**
   $$\Psi_{d,k}^{\mathrm{3pt}}(C_q) \ge \tilde{R}_d(0)^{-1} = \beta_q \vartheta_q^d \big(1 - O(\eta_q^d)\big), \qquad \lim_{d \to \infty} \big(\Psi_{d, \lfloor \theta d \rfloor}^{\mathrm{3pt}}(C_q)\big)^{1/d} = \vartheta_q \quad \forall \theta \in [0, 1],$$
   where $\eta_7 = 7/\vartheta_7^2 \approx 0.63596$ and $\eta_5 = 5^{-1/2} \approx 0.44721$.

*Proof.*
- *(Nonnegativity, $S_3$-symmetry, trace, edge-zero):* Since $g_d(u) \in [-1, 1]$, $s_d \ge 0$, giving $M_d \ge 0$. For $a \neq b \neq 0$, $-a \neq b - a \neq 0$ and $(-a)-(b-a) = -b \neq 0$, so evenness $s_d(-u) = s_d(u)$ yields $M_d(-a, b-a) = M_d(a,b)$; the boundary cases $(0,0)$, $(0,b)$, $(a,0)$, $(a,a)$ match $p_a = p_{-a}$ directly. Both $\mathrm{Tr}(M_d)$ and $(M_d \mathbf{1})(0)$ equal $x_0 + \sum_{a \neq 0} p_a$. Whenever $a \in \{0, \pm 1\}^d \setminus \{0\}$, $g_1(a_j) = 1$ for all $j$, so $s_d(a) = 0$, killing the entire $a$-th row $M_d(a, \cdot) = 0$ and forcing $\tilde{R}_d(a) = 0$.
- *(Exact all-$d$ PSD via Schur complement):* Since $M_d(0,0) = x_0 > 0$, $M_d \succeq 0$ iff its Schur complement on $V \setminus \{0\}$ is PSD. For $a \neq b \in V \setminus \{0\}$, noting $\beta^2 x_0 / \alpha_1^d = \beta^3$ and $p_a p_b / x_0 = \beta^3 \alpha_1^{3d} \tilde{s}_a \tilde{s}_b$:
  $$M_d(a,b) - \frac{p_a p_b}{x_0} = \beta^3 \alpha_1^{2d} \tilde{s}_a \tilde{s}_b \big(s_d(a-b) - \alpha_1^d\big) = \beta^3 \alpha_1^{2d} \tilde{s}_a \tilde{s}_b R_d(a,b).$$
  For $a = b \in V \setminus \{0\}$, $p_a - \frac{p_a^2}{x_0} = \beta^2 \alpha_1^{2d} \tilde{s}_a(1 - \beta \alpha_1^d \tilde{s}_a) = \beta^3 \alpha_1^{2d} \tilde{s}_a^2 (1 - \alpha_1^d) + \beta^2 \alpha_1^{2d} \tilde{s}_a (1 - \beta \tilde{s}_a)$, using the identity $(1 - t\alpha_1^d) - t(1 - \alpha_1^d) = 1 - t$ with $t = \beta \tilde{s}_a$. Because $R_d(a,a) = 1 - \alpha_1^d$ and $D := \operatorname{diag}(\beta^{3/2} \alpha_1^d \tilde{s}_a)$,
  $$\mathrm{Schur}_0(M_d) = D R_d|_{V \setminus \{0\}} D + \operatorname{diag}\!\big(\beta^2 \alpha_1^{2d} \tilde{s}_a (1 - \beta \tilde{s}_a)\big).$$
  Since $R_d \succeq 0$ (hence $R_d|_{V \setminus \{0\}} \succeq 0$) and $\tilde{s}_a = 1 - g_d(a) \le 1 - \min_u g_1(u) = c = \beta_q^{-1}$, every diagonal term is nonnegative, so $\mathrm{Schur}_0(M_d) \succeq 0$ and $M_d \succeq 0$ for all $d \ge 1$.
- *(Exact closed-form limit and $p$-RLT subleading sign):* Using $\sum_{a \neq 0} s_d(a) = \vartheta_q^d - 1$, $\mathrm{Tr}(M_d) = \beta_q^2 \frac{\vartheta_q^{2d}}{q^d} + \beta_q(1-\beta_q)\alpha_1^d$. Meanwhile, setting $\mu_j = \alpha_1 \hat{g}_1(j)$ and $m_r = \frac{1}{q}\sum_{j=0}^{q-1} \mu_j^r$, Parseval gives $S_2^{(d)} := \sum_{a} s_d(a)^2 = N^{-1}\sum_k \hat{s}_d(k)^2$ and $S_3^{(d)} := \sum_{a,b} s_d(a)s_d(b)s_d(a-b) = N^{-1}\sum_k \hat{s}_d(k)^3$ as exact finite sums of exponentials, notably $S_3^{(d)} = \frac{\vartheta_q^{3d}}{q^d} + (1 - 3m_1^d + 3m_2^d - m_3^d) - \frac{(1-\mu_0^d)^3}{q^d}$. Correcting for $(0,0)$ and the $3(N-1)$ boundary pairs $(0,a), (a,0), (a,a)$ gives
  $$\Sigma_d = \beta_q^3 S_3^{(d)} + (x_0 - \beta_q^3) + 3\big(\beta_q x_0 (\vartheta_q^d - 1) - \beta_q^3 (S_2^{(d)} - 1)\big) = \beta_q^3 \frac{\vartheta_q^{3d}}{q^d}\big(1 - O(\eta_q^d)\big).$$
  Dividing by $\mathrm{Tr}(M_d)$ yields $\tilde{R}_d(0)^{-1} = \beta_q \vartheta_q^d(1 - O(\eta_q^d))$. Moreover, in $x_0 \Sigma_d - \mathrm{Tr}(M_d)^2$, the leading $\beta_q^4 \vartheta_q^{4d}/q^{2d}$ terms cancel and the subleading $\vartheta_q^{3d}/q^{2d}$ coefficient is $(3 - 2)\beta_q^3(1 - \beta_q) = +\beta_q^3(1 - \beta_q) > 0$ (verified directly for $d=1..40$), so $\tilde{M}_d(0,0) \ge \tilde{R}_d(0)^2$. $\square$

### 2.2 Theorem 1b-2 (All-$d$ `4pt Fz>>0` Collapse on `Track M`, `proved (written proof)`)

Define the **4-point $S_4$-DNN (`4pt Fz>>0`)** cone on $\mathbb{Z}_q^d$ as the set of tensors $M_4 \in \mathbb{R}_{\ge 0}^{N \times N \times N}$ satisfying $S_4$-symmetry on $(0, a, b, c)$, $\sum_{a,b,c} M_4(a,b,c) = 1$, slice PSD constraints $F_z(a,b) := M_4(z,a,b) \succeq 0$ for every $z \in \mathbb{Z}_q^d$, and $\mathrm{Tr}(M_3) = R(0)$ where $M_3(a,b) := \sum_c M_4(a,b,c)$ and $R := M_3 \mathbf{1}$.

**Theorem 1b-2.** Set $\beta'_q := \beta_q^2 = 1/c^2$ ($\beta'_7 \approx 0.34929170$, $\beta'_5 \approx 0.52360680$), and define $q_4(u_0, u_1, u_2, u_3)$ depending solely on the set $U = \{u_0, u_1, u_2, u_3\}$ by: $x_0 = \beta'_q \alpha_1^d$ ($|U|=1$); $p_{u-v} = \beta'_q x_0 s_d(u-v)$ ($|U|=2$); $(\beta'_q)^3 s_d(u-v)s_d(u-w)s_d(v-w)$ ($|U|=3$); and $\frac{(\beta'_q)^4}{\alpha_1^{2d}} \prod_{0 \le i < j \le 3} s_d(u_i - u_j)$ ($|U|=4$). Normalizing $M_4(a,b,c) := q_4(0,a,b,c)/\Sigma_{4,d}$ gives for **all $d \ge 1$**:
1. $M_4 \ge 0$, $S_4$-symmetry, $\mathrm{Tr}(M_3) = R(0)$, and $F_z \succeq 0$ for **all** $z \in \mathbb{Z}_q^d$;
2. $R(a) = 0$ identically on $\{0, \pm 1\}^d \setminus \{0\}$;
3. $\Psi_{d,k}^{\mathrm{4pt-}F_z}(C_q) \ge R(0)^{-1} \ge \beta_q^2 \vartheta_q^d(1 - O(\eta^d))$ for all $k \in \{0, \dots, d\}$, hence $\lim_{d\to\infty}(\Psi_{d,\lfloor \theta d\rfloor}^{\mathrm{4pt-}F_z}(C_q))^{1/d} = \vartheta_q$ for **all $\theta \in [0, 1]$**.

*Proof.*
- *(Slice PSD $F_z \succeq 0$ for all $d, z$):* For $z=0$, $F_0 = M_3(\beta'_q) \succeq 0$ by Theorem 1b-1 since $\beta'_q < \beta_q$. For $z \neq 0$ with $s_d(z) = 0$, $F_z \equiv 0$. For $z \neq 0$ with $s_d(z) > 0$, row/col $z$ equals row/col $0$ ($q_4(0,z,z,b) = q_3(0,z,b) = q_4(0,z,0,b)$), so $e_z - e_0 \in \ker(F_z)$. Taking the Schur complement with respect to $0$ ($F_z(0,0) = p_z > 0$) on $V \setminus \{0, z\}$ and repeating the exact $(1 - t\alpha_1^d) - t(1 - \alpha_1^d) = 1 - t$ algebra with $t = \beta'_q \tilde{s}_a \tilde{s}_{z-a}$ yields:
  $$\mathrm{Schur}_{0,z}(F_z) = D_z R_d|_{V\setminus\{0,z\}} D_z + \operatorname{diag}\!\big((\beta'_q)^3 s_d(z)\alpha_1^{2d} \tilde{s}_a \tilde{s}_{z-a}(1 - \beta'_q \tilde{s}_a \tilde{s}_{z-a})\big),$$
  where $D_z = \operatorname{diag}((\beta'_q)^2 \sqrt{s_d(z)}\alpha_1^d \tilde{s}_a \tilde{s}_{z-a})$. Since $\tilde{s}_a \le c$ and $\tilde{s}_{z-a} \le c$, $\beta'_q \tilde{s}_a \tilde{s}_{z-a} \le \beta'_q c^2 = 1$, so every diagonal term is nonnegative and $F_z \succeq 0$ for all $d \ge 1$.
- *(Asymptotic limit):* For $U \sim \mathrm{Unif}(\mathbb{Z}_q^d)$, $\mathbb{E}[g_d(U)^2] = (T_2/q)^d$ with $T_2/q = \frac{1}{q}\sum_v g_1(v)^2 < 1$ ($0.582826$ on $C_7$, $0.658359$ on $C_5$). Setting $\eta := (T_2/q)^{1/3} < 1$, Markov gives $\Pr[|g_d(U)| \ge \eta^d] \le \eta^d$. By a union bound over the 6 differences $\{z,a,b,z-a,z-b,a-b\}$, at least a $(1 - 6(\eta^d + q^{-d}))$ fraction of triples $(z,a,b)$ satisfy $s_d(\cdot) \ge \alpha_1^d(1 - \eta^d)$ on all 6 pairs, giving $\Sigma_{4,d} \ge (\beta'_q)^4 \frac{\vartheta_q^{4d}}{q^d}(1 - O(\eta^d))$, while $R(0) = \Sigma_{3,d}/\Sigma_{4,d}$ with $\Sigma_{3,d} \le (\beta'_q)^3 \frac{\vartheta_q^{3d}}{q^d}(1 + O(\eta_q^d))$ from Theorem 1b-1. Hence $R(0)^{-1} \ge \beta_q^2 \vartheta_q^d(1 - o(1))$. $\square$

### 2.3 Exact `CLARABEL` $d = 1, 2, 3$ Benchmark & Closed-Form Convergence (`numerical` + `computer-assisted`)

Using exact $B_d \rtimes S_d$ Wedderburn block-diagonalization (`tol = 1e-9` for `3pt`, `tol = 1e-7` with $\mathrm{Stab}(z)$ reduction for `4pt` on `wick`), optimal `3pt S3-DNN` and `4pt Fz>>0` on $C_5$ and $C_7$ behave as follows:

| Graph & Dim | Relaxation | $M_{d,0}$ ($L_{u_1}^{\otimes d}$) | $M_{d,1}$ (1 $Q$-axis) | $M_{d,2}$ (2 $Q$-axes) | $M_{d,d}$ ($Q_q^{\otimes d}$) |
| :--- | :--- |---:|---:|---:|---:|
| $C_5$ ($d=1$) | `3pt S3-DNN` | `2.236068` | `2.000000` | — | `2.000000` |
| $C_5$ ($d=2$) | `3pt S3-DNN` / `4pt Fz>>0` | `5.000000` / `5.000002` | `5.000000` / `5.000000` | — | `5.000000` / `5.000000` |
| $C_5$ ($d=3$) | `3pt S3-DNN` (`root`) | `11.180340` (`2.23607`) | `10.962424` (`2.22144`) | `10.935670` (`2.21964`) | `10.935670` (`2.21964`) |
| $C_5$ ($d=3$) | `4pt Fz>>0` (`true primal`) | — | `10.733679` (`10.72949`) | — | `10.440433` (`10.00000`) |
| $C_7$ ($d=1$) | `3pt S3-DNN` | `3.317667` | `3.000000` | — | `3.000000` |
| $C_7$ ($d=2$) | `3pt S3-DNN` (`root`) | `11.006916` (`3.31767`) | `10.351224` (`3.21733`) | — | `10.269086` (`3.20454`) |
| $C_7$ ($d=2$) | `4pt Fz>>0` (`root`) | `11.006939` (`3.31767`) | `10.286209` (`3.20721`) | — | `10.002489` (`3.16267`) |
| $C_7$ ($d=3$) | `3pt S3-DNN` (`root`) | `36.517285` (`3.31767`) | `35.375031` (`3.28271`) | `35.341158` (`3.28166`) | `35.341170` (`3.28166`) |

*Closed-form $\tilde{M}_d(\beta_7)$ (`3pt`) and $\tilde{M}_{4,d}(\beta_7^2)$ (`4pt`) ratios $\tilde{R}_d(0)^{-1}/\vartheta_7^d$:*
- `3pt` ($C_7$, limit $\beta_7 = 0.59100905$): `d=1: 0.778954`, `d=2: 0.658488`, `d=3: 0.612676`, `d=4: 0.597684`, `d=6: 0.591622`, `d=10: 0.591014`, `d=20: 0.591009`.
- `4pt Fz>>0` ($C_7$, limit $\beta_7^2 = 0.34929170$): `d=1: 0.700636` (`min_eig = -1.33e-17`), `d=2: 0.491790` (`-5.04e-18`), `d=3: 0.398687` (`-2.46e-18`). Moreover, even the full $q^{2d} \times q^{2d}$ matrix $G_4((a,b),(c,d))$ satisfies $\lambda_{\min}(G_4) \ge -1.1432 \times 10^{-16}$ on $C_5^{1,2}$ (`25, 625`) and $C_7^{1,2}$ (`49, 2401`).

---

## 3. Part (1a) — Primal Non-Realizability Obstructions & Falsification of Low-Order Candidates

### 3.1 Exact Shell Decomposition & Primal Non-Realizability of $M^*$ and $\tilde{M}_d$

Grouping $a \in \mathbb{Z}_q^d$ by coordinate-type counts `(n_0, n_1, n_2)` (number of `0`, `+-1`, and `>=2` coordinates), the optimal `3pt S3-DNN` vectors $R^*$ concentrate overwhelmingly on mixed $(\pm 1, \ge 2)$ non-edges — closely mimicking genuine optimal codes (`C_7^2` `I_{10}` and `C_5^4` KF):

| Distribution / Optimizer | `(d,0,0)` ($R(0)$) | Pure `{0,+-1}` edge shells | Mixed `(+-1, >=2)` shells | Pure `>=2` shells |
| :--- |---:|---:|---:|---:|
| **`C_7^2` `3pt` `Q_7^2` (`10.2691`)** | `0.097380` | `0.000000` | `0.512553` (`(0,1,1)`) | `0.390067` |
| **`C_7^2` `3pt` `M_{2,1}` (`10.3512`)** | `0.090345` | `0.009643` | `0.506479` (`(0,1,1)`) | `0.393532` |
| **`C_7^2` Genuine `I_{10}` (`alpha=10`)** | `0.100000` | `0.000000` | **`0.520000`** (`(0,1,1)`) | `0.380000` |
| **`C_7^3` `3pt` `M_{3,1}` (`35.3750`)** | `0.027724` | `0.001200` | **`0.618327`** (`(0,2,1)+(1,1,1)+(0,1,2)`) | `0.352749` |
| **`C_5^4` Genuine `KF` (`25v`)** | `0.040000` | `0.000000` | **`0.576000`** | `0.384000` |

Why can no genuine $p \in \Delta(\mathbb{Z}_q^d)$ realize `3pt S3-DNN`'s $M^*$ or `S5(a)`'s $\tilde{M}_d$? Three exact obstructions separate them from $\mathrm{conv}\{M_p : p \in \Delta(\mathbb{Z}_q^d)\}$ (`proved` + `numerical`):
1. **Fourier Triple-Amplitude Excess ($M^*$):** For every genuine $p \in \Delta(\mathbb{Z}_q^d)$, $\widehat{M}_p(k_1, k_2) = \hat{p}(k_1)\hat{p}(k_2)\overline{\hat{p}(k_1+k_2)}$, forcing $|\widehat{M}_p(k_1, k_2)|^2 = \widehat{R}_p(k_1)\widehat{R}_p(k_2)\widehat{R}_p(k_1+k_2)$ identically. Optimal `3pt S3-DNN` $M^*$ violates this (`+4.904e-3` on `Q_7^2`, `+4.054e-3` on `M_{2,1}`, `+2.465e-4` on `C_7^3`, `+0.125` on `C_5^2`).
2. **Triple-Norm vs. Autocorrelation-Cube Deficit ($\tilde{M}_d$):** On $\tilde{M}_d$, $|\widehat{\tilde{M}}_d|^2 \le \widehat{R}_1\widehat{R}_2\widehat{R}_3$ holds everywhere (`max <= 4.44e-16` at $C_7^2$), **yet** the genuine-$p$ identity $\sum_{a,b} M_p(a,b)^2 = \sum_z R_p(z)^3$ fails strictly (`N^2 sum M^2 = 4.8872 < 7.6884 = N^2 sum R^3` on $C_7^2$, a non-convex concave lower bound on $\sum M^2$).
3. **0/1 Support-Packing Rank ($\mathrm{rank}_+$):** When $R_p|_{\{0, \pm 1\}^d \setminus \{0\}} = 0$ on $p \ge 0$, $|\mathrm{supp}(p)| \le \alpha(C_q^{\boxtimes d})$ forces $R_p(0) \ge 1/\alpha$, whereas both $M^*$ (`10.269 > 10`, `35.341 > 33`) and $\tilde{M}_d$ (on $\{0\} \cup W$ of size $7^d - 3^d + 1$) break this combinatorial rank cap.

### 3.2 Immediate Falsification Gate on Candidate Tensorizable Primal $p \ge 0$ Inequalities

| Candidate Inequality (Valid $\forall p \in \Delta$) | Calibration Quartet (`W32.3`, `C_5^4` KF, `C_5` `RADIUS`, `G_27`, `H_8`, `P_6`) | Asymptotic Collapse / Drift Verdict | Status |
| :--- | :--- | :--- | :--- |
| **`4pt Fz>>0`** ($M_4 \ge 0, F_z \succeq 0$) | Passes `C_5^2 = 5.0`, `C_5^4` KF, `C_5` `RADIUS` (Cayley primal outer bound); unreduced version fails `C_5, H_8` | Drops `Q_7^2` (`10.269 -> 10.002`), **yet drifts on `C_5^3` (`Q_5^3 = 10.4404 > 10.0`) AND collapses all-$d$ to $\vartheta_7$ by Theorem 1b-2** | **`refuted`** |
| **RLT $p$-Marginals** ($M(0,0) \ge R(0)^2$, $M(a,b) \le t R(a)$ with $t \ge R(0)$, Bochner $\widehat{R} \ge 0$) | Passes all Cayley controls automatically | **Already satisfied by $\tilde{M}_d$** (`M00/R0^2 >= 1` for $d=1..40$, $\max M(a,b)/R(a) = M_{00}/R_0$, $\min \widehat{R} > 0$), leaving Theorem 1b-1 intact | **`refuted`** |
| **Fixed-$r$ Copositive Marginal IS Bounds** ($\langle Q_q^{\otimes r}, \bar{R}_S \rangle \ge 1/\alpha_r$) | Passes all Cayley controls | **Vacuously satisfied** by $\tilde{M}_d$ for large $d$ since $\bar{R}_S \to q^{-r}\mathbf{1}$ gives $3^r/7^r > 1/\alpha_r$ | **`refuted`** |
| **Mixed-Shell $(\pm 1, \ge 2)$ Support Penalties / Cauchy–Schwarz** | **FAILS `C_7^2` `I_{10}` (`52.0%` on `(0,1,1)`) and `C_5^4` KF (`57.6%` on $(\pm 1, \ge 2)$)** | Real optimal independent sets rely on $(\pm 1, \ge 2)$ mass while keeping edges zero | **`refuted`** |
| **Entropy Margin $-\ln R(0) \le H(p) \le \ln N$ & Low-Order `POSTERIOR`** | `C_5^4` KF has $H(p) + \ln R(0) = 0$; `C_5` `RADIUS` has $E_{z_5} \to 0$ | Satisfied by $\tilde{M}_d$ (`-\ln \tilde{R}_d(0) = d\ln\vartheta_7 + \ln\beta_7 < d\ln 7$); 2-block `POSTERIOR` washes out at $n \gg 1/z$ | **`refuted`** |

---

## 4. Constructive Adaptation Analysis & Move 107 Prototypes

Closing `3pt S3-DNN` and `4pt Fz>>0` on `Track M` does **not** end primal/moment attacks; it isolates the exact hidden slack exploited by the `S5(a)` lifts $\widetilde{M}_d(\beta_7)$ and $\widetilde{M}_{4,d}(\beta_7^2)$ and shows precisely how an adapted relaxation must pinch it.

### 4.1 The Exact Slack Exploited by `S5(a)` (`proved (written proof)` + `numerical`)

For any genuine probability distribution $p \in \Delta(\mathbb{Z}_q^d)$, $M_p = \sum_x p(x) v_x v_x^\top$ is **cubic** in $p$, $R_p = M_p\mathbf{1}$ is **quadratic** in $p$, and for any flat $0/1$ independent-set indicator $p = |I|^{-1}\mathbf{1}_I$ (including `C_5^4` KF, `C_5` `RADIUS` trees, `I_{10}`, `I_{33}`):
$$\mathrm{Tr}(M_p^2) = \sum_{a,b} M_p(a,b)^2 = \sum_z R_p(z)^3 \ge R_p(0)^3, \qquad \operatorname{rank}_{\mathrm{eff}}(M_p) := \frac{\mathrm{Tr}(M_p)^2}{\mathrm{Tr}(M_p^2)} \le \frac{1}{R_p(0)}, \qquad M_p(0,a) = R_p(0)\,R_p(a)\;\forall a.$$
Because `3pt S3-DNN` and `4pt Fz>>0` only enforce degree-1 homogeneous conic constraints (`M >= 0, M >> 0, Tr(M) = R(0)`), the `S5(a)` lifts $\widetilde{M}_d(\beta_7)$ and $\widetilde{M}_{4,d}(\beta_7^2)$ exploit **flat-support spread** across $W = \mathbb{Z}_7^d \setminus \{0, \pm 1\}^d$ at scale $\beta_7 < 1$ ($\beta_7^2 < 1$):
- **Exponential effective-rank blowup (`proved` scaling, `numerical` verified $d=1..3$):** Every generic entry of $\widetilde{M}_d(\beta_7)$ is $\Theta(7^{-2d})$, so $\mathrm{Tr}(\widetilde{M}_d^2) = \Theta(7^{-2d})$ while $\widetilde{R}_d(0)^3 = \Theta(\vartheta_7^{-3d})$, forcing:
  $$\frac{\mathrm{Tr}(\widetilde{M}_d^2)}{\widetilde{R}_d(0)^3} \sim \left(\frac{\vartheta_7^3}{49}\right)^d \approx 0.74525^d \to 0, \qquad \operatorname{rank}_{\mathrm{eff}}(\widetilde{M}_d) \sim \left(\frac{49}{\vartheta_7^2}\right)^d \approx 4.4518^d \gg \vartheta_7^d.$$
  Explicitly on $C_7$ (`d=1,2,3`): `Tr(M^2)/R(0)^3` drops `1.2823 -> 0.7750 -> 0.3885` for `3pt` (`eff_rank = 9.35 > 7.25 = 1/R(0)` at `d=2`; `57.59 > 36.52 = vartheta_7^3` at `d=3`, algebraic rank `41` and `317`) and `1.1036 -> 0.5619 -> 0.2367` for `4pt` $\widetilde{M}_{4,d}(\beta_7^2)$ (`eff_rank = 9.63` at `d=2`, `61.51 > 36.52` at `d=3`).
- **Complementary Cheat (`M^*` vs `S5(a)`):** Finite-$d$ `3pt` optimizers $M^*$ (`Q_7^2`: `sumM2/R0^3 = 1.7501`, `eff_rank = 5.87`) avoid rank blowup by violating the bispectral phase identity ($|\widehat{M}^*|^2 - \widehat{R}_1\widehat{R}_2\widehat{R}_3 = +4.904 \times 10^{-3}$), whereas `S5(a)` satisfies $|\widehat{M}|^2 \le \widehat{R}_1\widehat{R}_2\widehat{R}_3$ (`<= 4.44e-16`) by blowing up $\operatorname{rank}_{\mathrm{eff}} \sim 4.4518^d$ (`N^2 sum M^2 = 4.8872 < 7.6884 = N^2 sum R^3` at $d=2$).

### 4.2 Three Constructive Move 107 Adaptation Prototypes (`conjecture` + Verified Filters)

| Prototype | Exact Mechanism | Rejects `S5(a)` ($\beta_7, \beta_7^2$)? | Passes `C_5^4` KF / `C_5^2` / `C_5` `RADIUS`? | Open Submultiplicativity / Algorithmic Catch |
| :--- | :--- | :--- | :--- | :--- |
| **P1. DC / Reverse-Convex Flat-Norm Pinch** | `3pt`/`4pt` + **non-convex DC constraint** $\mathrm{Tr}(M^2) \ge R(0)^3$ (or $\mathrm{Tr}(M^2) = \sum_z R(z)^3$) **coupled with flatness** $M(0,0) \le (1+\delta)R(0)^2$ + bispectral $|\widehat{M}|^2 \le \widehat{R}_1\widehat{R}_2\widehat{R}_3$. | **YES (exponentially):** `Tr(M_tilde^2)/R_tilde(0)^3 = 0.775 -> 0.388 -> 0.745^d` (`4pt`: `0.562 -> 0.237`). Adding spike $\epsilon E_{00}$ ($\epsilon \sim \vartheta_7^{-3d/2}$) to satisfy `Tr(M^2) >= R(0)^3` breaks $M(0,0) \le (1+\delta)R(0)^2$ by $\vartheta_7^{d/2}$. | **YES (exact):** `C_5^4` KF (`sumM2/R0^3 = 5.800`, `M00/R0^2 = 1.000`), `C_5^4` `RADIUS` (`7.8125`, `1.000`), `C_7^2 I_{10}` (`2.662`, `1.000`), `C_5^2 = 5.0`. | Reverse-convex (`Tr(M^2) >= ...`) requires DC cutting planes / Frank–Wolfe / piecewise-convex outer envelopes (a single linear tangent cut fails globally); submultiplicativity is **open** (`conjecture`), and mixing $\epsilon M_{I_0}$ at $|I_0| \sim \vartheta_7^{d/2}, \epsilon \sim \vartheta_7^{-d}$ must still be audited against $M(0,a) = R(0)R(a)$. |
| **P2. `POSTERIOR` $n \gg 1/z$ Coupled to `M_{d,k}` Mixed-Mode Variance** | Require `S1` adjusted entropy excess $\Delta H_{d,k} > 0$ (`Lemma X3`) or `POSTERIOR` $H(X\mid L)/n$ vs $F_7(p_0 + c E_z)$ to constrain genuine $0/1$ indicators directly on mixed modes of $(M_{d,k})_{\mathrm{sym}}$, bypassing shift-reduced $\widetilde{M}_d$ completely. | **YES:** $\widetilde{M}_d$ spreads uniformly across $W$ (which has $E_z = 0$ *only* because $W$ is not an independent set and lacks $0/1$ support rank $\le \vartheta_7^d$). | **YES at $C_5$ (`RADIUS`):** must explicitly separate $C_7$ cubic arithmetic ($1-u_1-2u_1^2+u_1^3=0$, $\vartheta_7^d \notin \mathbb{Q}$) from $C_5$ at $z_5$ where $E_{z_5} \to 0$. | By `TRACK2_POSTERIOR_CROSS_AXIS.md`, 2-block / cross-axis conditioning washes out at $n \gg 1/z$; requires a genuine all-$n$ `S1`/`POSTERIOR` invariant (`conjecture`). |
| **P3. Non-Toeplitz Galois-Coupled `M^{(t)}` Lifts** | Replace fixed-order $3^d$-Toeplitz frames and shift-reduced $k=3,4$ moments with higher-degree / Galois-conjugate ($u_1, u_2, u_3$) rank-bounded matrix lifts coupling $\mathbf{1}_I$ across $S_d$-symmetric tensor blocks of rank $\le \mathrm{poly}(d)\,\alpha(C_7^{\boxtimes d})$. | **YES in principle:** `S5(a)`'s $\widetilde{M}_d$ has rank $7^d - 3^d + 1$ (`41` at $d=2$, `317` at $d=3$) and $\operatorname{rank}_{\mathrm{eff}} \sim 4.4518^d \gg \vartheta_7^d$, incompatible with any nuclear-norm / $\operatorname{rank}_{\mathrm{eff}} \le \vartheta_7^d$ bound. | **YES** for nuclear-norm / $\mathrm{Tr}(M^2) \ge R(0)^3$ bounds on true flat codes (`eff_rank = 4.31 < 25` on `C_5^4` KF). | Standard nuclear-norm relaxation $\mathrm{Tr}(M) \ge R(0)$ is already tautological (`Tr(M) = R(0)`), so bounding rank from above requires the **non-convex** spectral/Schatten-$2$ norm $\mathrm{Tr}(M^2) \ge R(0)^3$ (`P1`) or exact `C_7` cubic Galois structure (`conjecture`). |

---

## 5. Calibration & Standalone Verification (`checks/check_track1_3pt_primal.py`)

Verified under `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error research/08_open_exploration/2026-12-31_move106-3pt-b56-stage37-gln/checks/check_track1_3pt_primal.py` (`exit 0`, `"status": "PASS"`):
1. **Extended Calibration Quartet:** `calibration_suite.run_selftest()` (`W32.3`, `C_5`, `C_5^4` KF `-16/625`, `G_27` rank 7 & 45-triangle $L_{0.2}$), `H_8 \le C_7` (`\alpha=3, \alpha^2=10, \vartheta=3.301694`), `P_6 \equiv \overline{H_8}` (`\vartheta=3.0`), and `C_5^6` `RADIUS` tree at $z_5$.
2. **All-$d$ Collapse Proofs (Theorems 1b-1 & 1b-2):** Exact $\mathbb{Q}(\rho)$ (`C_7`) and $\mathbb{Q}(\phi)$ (`C_5`) field-ring checks (pure stdlib `Fraction`) of $s_1, g_1, c, \beta_q, T_1, \mu_q$, exact entrywise verification of the Schur-complement decompositions $\mathrm{Schur}_0(M_d)$ and $\mathrm{Schur}_{0,z}(F_z)$ on $C_5^{1,2}$ and $C_7^{1,2}$, exact $R_d$ eigenvalue nonnegativity, $T_2/q < 1$, closed-form $\Sigma_d / \mathrm{Tr}(M_d)$ convergence for $d=1..50$, and `CLARABEL` live checks (`C_5^{1,2}`, `C_7^{1,2}` `3pt`; `C_5^1, C_7^1` `4pt Fz>>0`) cross-checked against curated `wick` `d=3` data in `data/track1_3pt_primal.json`.
3. **Part (1a) Non-Realizability & Falsifications:** Live checks of $|\widehat{M}^*|^2 - \widehat{R}_1\widehat{R}_2\widehat{R}_3$ excess (`Q_7^2`, `M_{2,1}`) vs $\tilde{M}_2$ (`<= 1e-13`), $\sum M^2 < \sum R^3$, $M_{00} \ge R_0^2$, $\widehat{R} \ge 0$, $\|p\|_\infty$-RLT ratios, and genuine-code shell weights (`C_7^2 I_{10}`, `C_5^4` KF, `C_7^3 I_{33}`).

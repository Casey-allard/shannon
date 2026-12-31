# Track 1 — Multi-Layer / Dense Fluid Coupling (`1a`) & Primal Pointwise $p \ge 0$ 3-Point+ Cubic-Phase Invariants (`1b`)

**Campaign:** Move 105 (`2026-12-31_move105-multilayer-3pt-b56-unpinned`) · **Milestone:** 1 (`M1`) · **Seams:** `S1` (Upper, $\Theta < \vartheta$) $\leftrightarrow$ `S6` (`Track M`)  
**Source Baseline:** `3d27182121c4b838384934e19035cb832f4fb68a` (`origin/main`)  
**Builds on:** [`TRACK1_CONTINUOUS_TRACKM.md`](../../2026-12-31_move104-continuous-trackm-posterior-extraction/phase1_moves/TRACK1_CONTINUOUS_TRACKM.md), [`S6_TRACKM_EQUIVALENCE.md`](../../2026-12-31_move102-cross-seam-resolutions/phase1_moves/S6_TRACKM_EQUIVALENCE.md), [`PROOF_NOTE_M94.md`](../../2026-12-27_move94-wiles-cubic-galois-tensor-s0123-sandwich-and-c5-4-switched-census/PROOF_NOTE_M94.md)  
**Curated Data:** [`data/track1_fluid_and_3pt.json`](../data/track1_fluid_and_3pt.json) · **Standalone Verifier:** [`checks/check_track1_multilayer_3pt.py`](../checks/check_track1_multilayer_3pt.py) (`PASS`, `-W error`, single-threaded)

---

## 1. Prior-Art Lookup, Broken Assumptions & Implication Challenge

- **Closed Buckets & Assumptions Broken:**
  - *(1a)* Drops Move 104's single-layer sparse-support (`supp <= 10`, $\|p_A\|_2^2 \ge 1/10 > \vartheta_7^{-2}$), product, circulant, linear, and 1-step Markov restrictions on $K_s^{\otimes d}$ ($s \in (u_1, 1)$), testing **multi-layer tree-keyed** $p(x_1,\dots,x_r) = \prod_{t=1}^r p_t(x_t - f_t(x_{<t}))$ and **dense-$p_A$** ($\|p_A\|_2^2 \le \vartheta_7^{-d_1}$) fluid distributions across $d \in \{4, 6, 8\}$ (`2+2`, `3+3`, `2+2+2`, `1^6`, `4+4`, `2+2+2+2`).
  - *(1b)* Drops Move 104's autocorrelation-only Bochner cone ($R \ge 0, \widehat{R} \ge 0$, which collapses universally to $R = r_{\mathrm{Lov}}^{\otimes d}$), $\delta_{\mathrm{face}}$-only bounds (`C_5^4` KF `-16/625` & near-uniform $C_7^2$), and $C_5$-blind bispectral chirality (`B42`/`M94`), testing genuine **pointwise $p \ge 0$ 3-point+ / bispectral / cubic-phase ($1 - u_1 - 2u_1^2 + u_1^3 = 0$) invariants** against the full 7-benchmark falsification gate.
- **Implication Challenge (`AGENTS.md` Rule 2):**
  - Constructing $p_d \in \Delta(\mathbb{Z}_7^d)$ with $\frac{1}{d}\ln(p_d^\top K_s^{\otimes d} p_d) \to -\ln\vartheta_7$ at fixed $s \in (u_1, 1)$ would refute `S1` $m_d(s)$ and `Track M` $\Theta_{\mathrm{mix}}$ directly without settling $\Theta(C_7) = \vartheta(C_7)$. Conversely, proving a uniform barrier strictly below $\vartheta_7$ for all $p \in \Delta(\mathbb{Z}_7^d)$ (or a multi-axis primal inequality bounding $-\mathcal{C}_{d,k}^{\mathrm{mix}}(p)$ below $\delta_{\mathrm{face}}(p) + \Delta_{\mathrm{unc}}(p)$ as $d \to \infty$ at $k/d \to \theta$) proves $\Theta(C_7) < \vartheta(C_7)$.

---

## 2. Part (1a) — Multi-Layer Tree-Keyed & Dense-$p_A$ Fluid Investigation on $K_s^{\otimes d}$

### 2.1 Exact Multi-Layer Chain Laws, Shift-Fiber & All-Clique Averaging Bounds (`proved (written proof)`)

Let $p(x_1,\dots,x_r) = \prod_{t=1}^r p_t(x_t - f_t(x_{<t}))$ on $\mathbb{Z}_7^d$ ($d = \sum_{t=1}^r d_t$) with arbitrary adaptive shifts $f_t: \mathbb{Z}_7^{d_1+\dots+d_{t-1}} \to \mathbb{Z}_7^{d_t}$, and let $s \in (u_1, 1)$ with $K_s = I + sA_7$.

1. **Theorem 1a-1 (Exact Multi-Layer Chain Identities):** Because every shift $x_t \mapsto x_t - f_t(x_{<t})$ is a bijection at fixed $x_{<t}$,
   $$\|p\|_2^2 = \prod_{t=1}^r \|p_t\|_2^2, \qquad H(p) = \sum_{t=1}^r H(p_t), \qquad p^\top K_s^{\otimes d} p \ge \|p\|_2^2 = \prod_{t=1}^r \|p_t\|_2^2.$$
2. **Theorem 1a-2 (2-Layer Shift-Fiber & All-Clique Averaging Bounds):** Write any 2-layer split as $p(x_1, x_2) = p_A(x_1) p_B(x_2 - f(x_1))$ ($d = d_1 + d_2$), with pushforward $\mu(\Delta) := \sum_{x_1: f(x_1)=\Delta} p_A(x_1)$ and $g_B(\Delta) := (T_\Delta p_B)^\top K_s^{\otimes d_2} p_B \ge 0$.
   - *(i) Same-shift fiber bound:* Dropping off-fiber pairs ($f(x_1) \ne f(x_1')$) where $K_s^{\otimes d_1} \ge 0$ and $g_B \ge 0$ yields:
     $$p^\top K_s^{\otimes d} p \ge \sum_{\Delta \in \mathbb{Z}_7^{d_2}} \mu(\Delta)^2 \, m_{d_1}(s) \, (p_B^\top K_s^{\otimes d_2} p_B) \ge \|\mu\|_2^2 \, m_{d_1}(s) m_{d_2}(s).$$
     When $f$ uses at most $C$ distinct shifts, $\|\mu\|_2^2 \ge 1/C$ gives $\frac{1}{C} m_{d_1}(s) m_{d_2}(s)$, which exceeds $\vartheta_7^{-d_1} m_{d_2}(s)$ iff $C < m_{d_1}(s) \vartheta_7^{d_1}$ (at $d_1=2, s=0.60$, $m_2(0.60)\vartheta_7^2 \approx 1.0267 < 2$, so this fiber bound only gives a strict gap for trivial $C=1$; by contrast, $|\mathrm{supp}(p_A)| \le 10$ gives $\|p_A\|_2^2 \ge 1/10 > \vartheta_7^{-2}$ directly via the diagonal-$x_1$ bound without the $m_{d_1}(s)$ factor).
   - *(ii) All-clique averaging bound (no sparse-$p_A$ or bounded-shift assumption):* On each $2^{d_1}$-clique $C_y := y + \{0,1\}^{d_1} \subset C_7^{\boxtimes d_1}$, every pair $(x_1, x_1')$ satisfies $K_s^{\otimes d_1}(x_1, x_1') \ge s^{d_1}$. Moreover, for any empirical shift law $\nu_y \in \Delta(\mathbb{Z}_7^{d_2})$ on $C_y$,
     $$\nu_y^\top G_B \nu_y = (\nu_y * p_B)^\top K_s^{\otimes d_2} (\nu_y * p_B) \ge m_{d_2}(s).$$
     Counting clique memberships ($2^{d_1 - w}$ cliques contain a pair of Hamming weight $w$) gives $K_s^{\otimes d_1}(x_1, x_1') \ge (s/2)^{d_1} \sum_{y \in \mathbb{Z}_7^{d_1}} \mathbf{1}_{C_y}(x_1)\mathbf{1}_{C_y}(x_1')$ entrywise for all $s \in (0, 1]$ (since $s^w \ge s^{d_1} 2^{-w} \iff s^{d_1-w} \le 2^w$ for $0 \le w \le d_1$). Summing over $y \in \mathbb{Z}_7^{d_1}$ and applying Cauchy–Schwarz ($\sum_y p_A(C_y)^2 \ge 7^{-d_1} 2^{2d_1}$) yields:
     $$p^\top K_s^{\otimes (d_1+d_2)} p \ge \left(\frac{s}{2}\right)^{d_1} \!\left(\sum_{y \in \mathbb{Z}_7^{d_1}} p_A(C_y)^2\right) m_{d_2}(s) \ge \left(\frac{2s}{7}\right)^{d_1} m_{d_2}(s) \qquad \forall s \in (0, 1].$$
   - **Scope & First Unproved Implication (`open`):** Because $\frac{2s}{7} < \vartheta_7^{-1}$ (e.g. $1.2/7 = 0.1714 < 0.3014$), the all-clique averaging bound proves non-zero collision survival under arbitrary dense $p_A$ and arbitrary $f$, but does **not** alone establish an asymptotic barrier strictly above $\vartheta_7^{-d}$ for unrestricted-shift dense-$p_A$ trees as $r \to \infty$ (that remains equivalent to `S1` / `Track M`).

### 2.2 `wick` CPU Optimization across $d = 4, 6, 8$ and $s \in \{0.60, 0.70, 0.80\}$ (`numerical`)

Optimizing multi-layer tree-keyed and dense-$p_A$ ($\|p_A\|_2^2 \le \vartheta_7^{-d_1}$) distributions on `wick` (interleaved greedy shift descent + box-constrained Frank–Wolfe on $p_A$ + Fourier-exact Pairwise-FW on $p_B$, and vectorized block-slice gradient updates for $d=6,8$, reporting $(p^\top K_s^{\otimes d} p)^{-1/d}$ vs $\vartheta_7 = 3.317667$):

| Dim & Structure | Family / Constraint | $s = 0.60$ | $s = 0.70$ | $s = 0.80$ |
|---|---|---:|---:|---:|
| $d=4$ (`unconstrained`) | Pairwise-FW (`m_4(s)^{-1/4}`) | `3.266108` | `3.231745` | `3.227021` |
| $d=4$ (`2+2`) | Free $p_A$ (`supp=25,16,16`) | `3.266325` | `3.199370` | `3.153872` |
| $d=4$ (`2+2`) | Dense $p_A$ (`supp>=12`, $\|p_A\|_2^2 \le 0.067 < \vartheta_7^{-2}$) | `3.265251` | `3.189743` | `3.141088` |
| $d=4$ (`2+2`) | Full-uniform $p_A = \frac{1}{49}\mathbf{1}$ | `3.224575` | `3.113188` | `3.033193` |
| $d=6$ (`3+3`) | Free $p_A$ (`supp=101,47,57`) | `3.260554` | `3.185888` | `3.128769` |
| $d=6$ (`3+3`) | Dense $p_A$ (`supp>=40`, $\le \frac{1}{40} < \vartheta_7^{-3}$) | `3.261061` | `3.176498` | `3.124146` |
| $d=6$ (`2+2+2`) | 3-layer tree (sparse vs dense12 $p_1$) | `3.261443` / `3.220589` | `3.208997` / `3.029813` | `3.179452` / `3.090048` |
| $d=6$ (`1^6`) | 6-layer tree (free vs dense4) | `3.243551` / `3.181818` | `3.139090` / `2.932535` | `3.042812` / `2.693004` |
| $d=8$ (`4+4`) | Dense $p_A$ (`supp>=130`, $\|p_A\|_2^2 \le 0.0055 < \vartheta_7^{-4}$) | `3.234571` | `3.104046` | `2.994066` |
| $d=8$ (`2+2+2+2`) | 4-layer tree (`sparse` / `dense12` / `unif49` $p_1$) | `3.2533` / `3.2117` / `3.2006` | `3.1926` / `3.0124` / `2.9709` | `3.1418` / `2.8248` / `2.7648` |

**Conclusion for (1a):** Across every tested dimension ($d=4,6,8$) and architecture (`2+2`, `3+3`, `2+2+2`, `1^6`, `4+4`, `2+2+2+2`), dense-$p_A$ and multi-layer tree-keyed distributions **do not collapse** toward $\vartheta_7 = 3.317667$: forcing dense $p_A$ strictly degrades the root (`3.265 -> 3.261 -> 3.235` at $s=0.60$). Thus Move 104's dense-$p_A$ / multi-layer fluid loophole fails numerically to break `S1` / `Track M`, while proving an exact all-$r$ asymptotic barrier strictly above $\vartheta_7^{-d}$ for unrestricted-shift trees remains open.

---

## 3. Part (1b) — Primal Pointwise $p \ge 0$ 3-Point+ & Cubic-Phase Invariants

### 3.1 The 3-Point $S_3$-DNN Cone (`M_p`): Breaking Autocorrelation Collapse vs. Asymptotic Drift

For any $p \in \Delta(\mathbb{Z}_q^d)$, define the shift-reduced 3-point matrix $M_p \in \mathbb{R}^{q^d \times q^d}$ by:
$$M_p(a, b) := \sum_{x \in \mathbb{Z}_q^d} p(x) p(x+a) p(x+b).$$
It satisfies five exact linear/conic laws (`proved (written proof)`):
1. $M_p \ge 0$ (entrywise nonnegative) and $M_p = \sum_x p(x) v_x v_x^\top \succeq 0$ ($v_x(a) = p(x+a)$).
2. $S_3$-symmetry: $M_p(a, b) = M_p(b, a) = M_p(-a, b - a)$.
3. Marginal & Trace identities: $M_p \mathbf{1} = R_p$ ($R_p = p * p^{\mathrm{rev}}$), $\mathbf{1}^\top M_p \mathbf{1} = 1$, and $\mathrm{Tr}(M_p) = \|p\|_2^2 = R_p(0)$.
4. **Bispectral $2 \times 2$ Schur Theorem (`proved (written proof)` + verified to `4.52e-12`):** For **any** $M \succeq 0$ satisfying $S_3$-symmetry, $\widehat{M}(\xi, -\xi) = \widehat{R}(\xi) \ge 0$ identically, and the $2\times 2$ Fourier Gram matrix forces:
   $$|\widehat{M}(\xi, \eta)|^2 \le \min\!\big(\widehat{R}(\xi)\widehat{R}(\eta),\; \widehat{R}(\xi)\widehat{R}(\xi+\eta),\; \widehat{R}(\eta)\widehat{R}(\xi+\eta)\big) \qquad \forall \xi, \eta \in \mathbb{Z}_q^d.$$
   Thus `Bispectral 2x2 Schur` is automatically implied by `3pt S3-DNN` (`M >= 0, M >> 0, S_3-sym`).

**Results & Exact Obstruction of `3pt S3-DNN`:**
- **Universal Autocorrelation Separation (`proved (written proof)` + `CLARABEL`):** Summing out $d-1$ coordinates projects any $d$-dimensional `3pt S3-DNN` matrix $M_d$ to a valid 1D `3pt S3-DNN` matrix $\overline{M}_i$ with row sum equal to the 1D marginal $R_d|_i$. In 1D on $C_7$, `CLARABEL` certifies that $(1-\varepsilon) r_{\mathrm{Lov}} + \varepsilon (\mathbf{1}/7)$ is **strictly infeasible** for all $\varepsilon \in [0, 0.30]$ (`feasible` at $\varepsilon \ge 0.40$). Hence `3pt S3-DNN` **forbids $R = r_{\mathrm{Lov}}^{\otimes d}$ for all $d \ge 1$**.
- **Calibration & Finite-$d$ Bounds (`CLARABEL`):**
  - $C_5^1$ ($L_{u_1}$): `2.236068 = sqrt(5)`; $C_5^2$ ($(M_{2,1})_{\mathrm{sym}}$): `5.000000`.
  - $C_7^1$: `3.317667` on $L_{u_1}$, `3.183016` on $K_{0.70}$, `3.000000` on $Q_7$.
  - $C_7^2$: `10.351225 < 11.0069 = vartheta_7^2` on $(M_{2,1})_{\mathrm{sym}}$, `10.269087` on $Q_7^{\otimes 2}$, `10.465281` (`root = 3.235009`) on $K_{0.70}^{\otimes 2}$.
- **Why `3pt S3-DNN` Still Fails to Prove $\Theta(C_7) < \vartheta_7$ (`proved` at $\theta = 0$; `numerical` drift for $\theta > 0$):**
  1. *$\theta = 0$ collapse:* In 1D on $L_{u_1}$, a **non-$r_{\mathrm{Lov}}$ rank-3** matrix $M_1^*$ with $R_1^* \approx [0.1668, 0.1213, 0.1578, 0.1375, 0.1375, 0.1578, 0.1213]$ achieves $\langle L_{u_1}, R_1^* \rangle = \vartheta_7^{-1}$ (at the cost of $\langle Q_7, R_1^* \rangle = 0.40935$), so $(M_1^*)^{\otimes d}$ collapses $L_{u_1}^{\otimes d}$ identically for all $d \ge 1$.
  2. *$\theta > 0$ upward drift (`d=1 -> 2 -> 3`):* In $d \ge 2$, `3pt S3-DNN` satisfies the 1D marginal requirement $R_d|_i(\pm 1) \gtrsim 0.12$ by placing weight on zero-weight non-edges $(\pm 1, \ge 2)$ of $(M_{d,k})_{\mathrm{sym}}$ (`R2(1,2)=0.0378`, `R2(1,3)=0.0255`, while `R2(0,1)=0.0010`). Consequently, optimal roots drift upward: on $C_7$, $Q_7^d$ jumps `3.0000 -> 3.2045` ($d=1 \to 2$), $K_{0.70}^{\otimes d}$ jumps `3.1830 -> 3.2350`, and $(M_{d, d/2})_{\mathrm{sym}}$ jumps `3.1548 -> 3.2173`. On $C_5^3$ (`wick` $B_3 \times S_3$ orbit-compressed `CLARABEL`), `3pt S3-DNN` jumps above true primal bounds toward $\vartheta_5^3 = 11.180340$: `(3,1) = 10.962418` (vs true primal `10.729490`), `(3,2) = 10.935665` (vs true primal `10.285532`), and `(3,3) = 10.935664` (vs $\alpha(C_5^3) = 10.0$).
  3. *Non-Cayley failure of edge-zero unreduced 3-tensors:* Dropping shift-reduction to general graphs via $T(z,\cdot,\cdot) \succeq 0$ with $X|_{E(G)} = 0$ collapses to $\alpha(G)$ at level 1 (`C_5: 2.0 < sqrt(5)`, `H_8: 3.0 < sqrt(10)`, `P_6: 3.0`, `C_7: 3.0`, `G_27: 7.0`), failing the `C_5` and `H_8` calibration controls.

### 3.2 Falsification of Analytic Cubic-Phase ($S_{03}$), Galois ($u_2 > 1$), and $v_1$-KL Candidates (`agy` + exact checks)

Testing the two sharpest analytic candidates suggested by `agy` (`gemini-4-neon-low`) and $D_{\mathrm{KL}}(v_1/7^d \| \mathbf{1}/7^d)$ directly against the 7-benchmark gate:

| Candidate Inequality | Escapes $r_{\mathrm{Lov}}^{\otimes d}$? | `C_5^2` / `C_5^4` KF | `H_8` / `P_6=3` / `W32.3` | `G_27` | Near-Uniform `C_7^2` | Verdict |
|---|---|---|---|---|---|---|
| **3pt $S_3$-DNN** ($M \ge 0, M \succeq 0, S_3$-sym) | **Yes** (`eps <= 0.30` infeasible all $d$) | **Pass** (`5.0`, feasible) | n/a (Cayley only; edge-zero fails `H_8`) | n/a (non-Cayley) | **Pass** | **Partial** (kills $r_{\mathrm{Lov}}^{\otimes d}$, but drifts upward $d=1\to 2\to 3$) |
| **Unreduced $T(z,\cdot,\cdot) \succeq 0$ ($X|_{E}=0$)** | Yes (`< 3.318`) | **FAIL** (`C_5 = 2.0 < sqrt(5)`) | **FAIL** (`H_8 = 3.0 < sqrt(10)`) | `7.0` | n/a | **REFUTED** (non-multiplicative level-1 NPA) |
| **Zero-mode skewness** ($-\sum p_Z^3 - q^{-d}\|p_Z\|_2^2$) | Yes (bispectral) | **Pass** (`-0.0256`, `-0.00147`) | **Pass** | **Vacuous** | **Vacuous** (`-8.33e-6 < 0`) | **REFUTED** ($\sum p_Z^3 > 0$ on IS: `I_33` gives `-0.000597`) |
| **Galois $u_2>1$ 3pt PSD** ($\sum_x p(x)((L_{u_2}^{\otimes d} - \alpha L_{u_1}^{\otimes d})p)(x)^2 \ge 0$) | Formally yes | **Pass** | **Pass** | **Weak** (no $M_p \ge 0$) | **Collapses to $L^2$** ($O(\varepsilon^3)$ at $\alpha_0$) | **REFUTED** (linearizes to trivial 2-point on $u + \varepsilon \delta$) |
| **Pointwise $D_{\mathrm{KL}}(v_1/7^d \| \mathbf{1}/7^d)$** | Yes (if $v_1 \equiv 1$ forbidden off-face) | **Zero** (`0` on `C_5^4` KF) | n/a | n/a | **Zero** (`0` on $(1,3)$-mode) | **Insufficient alone** (vanishes whenever $\lambda_L=0$ kills $v_1 - 1$) |

---

## 4. Settled Findings vs. Exact Missing Analytic Ingredient

- **Settled in Move 105 Track 1:**
  1. **Multi-layer / dense-$p_A$ fluid loophole (1a) does NOT collapse $K_s^{\otimes d}$ to $\vartheta_7^{-d}$ (`numerical` + `proved`):** All `wick` optimizations across $d=4,6,8$ stay strictly below `3.27 < vartheta_7`, dense $p_A$ strictly degrades the root, and the exact chain laws + shift-fiber + all-clique averaging lower bound $p^\top K_s^{\otimes(d_1+d_2)} p \ge (2s/7)^{d_1} m_{d_2}(s)$ hold for all $s \in (0, 1]$.
  2. **Exact separation of $R = r_{\mathrm{Lov}}^{\otimes d}$ via 3-point $S_3$-DNN (`proved` + `CLARABEL`):** Any realizable $p \in \Delta(\mathbb{Z}_7^d)$ lies in `3pt S3-DNN` (which also automatically implies all Bispectral $2\times 2$ Schur bounds), forbidding $(1-\varepsilon)r_{\mathrm{Lov}}^{\otimes d} + \varepsilon u^{\otimes d}$ for all $\varepsilon \in [0, 0.30]$ across all $d \ge 1$.
  3. **Sharp obstruction of pure PSD / skewness / fixed-level 3-point relaxations (`proved` + `CLARABEL`):** Unreduced edge-zero $T(z,\cdot,\cdot) \succeq 0$ fails `C_5` and `H_8`; zero-mode skewness and Galois $u_2$ PSD fail/trivialize on IS and near-uniform $C_7^2$; and `3pt S3-DNN` drifts upward with $d$ (`Q_7^2: 3.00 -> 3.2045`, `C_5^3: 10.962 > 10.729`) by routing marginal $\pm 1$ mass onto zero-weight non-edges.
- **Exact Missing Analytic Ingredient (`open`):** A **tensorizing (submultiplicative) non-PSD inequality** combining **nonnegative pointwise witnesses** ($p \ge 0$, $v_1 \ge 0$, $M_p \ge 0$) with the **entropy-margin / $L_{u_1}$ mixed-mode trade-off** on $(M_{d,k})_{\mathrm{sym}}$ that: (i) cannot route $\pm 1$ 1D marginal mass freely onto $(\pm 1, \ge 2)$ non-edges at large $d$, (ii) does not linearize to $L^2$ around uniform $p = \mathbf{1}/q^d$, and (iii) allows `-16/625` cancellation on `C_5^4` KF while penalizing $C_7$'s cubic arithmetic ($1 - u_1 - 2u_1^2 + u_1^3 = 0$).

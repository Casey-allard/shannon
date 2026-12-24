# Move 13 — Door 3: Chair T1 All-$r$ Proof Attempt for $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$

**Date:** 2026-12-23 · **Chair:** T1 (Algebraic & Structural)  
**Target:** Unconditional all-$r$ proof of $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$ (i.e., $\exists c > 0$ such that $\Sigma_{\mathrm{Core}}(H^\perp) \ge e^{cn} - 1$ for every edge-free $H \in \mathbb{F}_7^{r \times n}$).  
**Certified Corridor (unchanged):** `3.258840066218353` [`proved (Lean)`] `<= 3.2588407547461085` [`C23`, `d=700`] `<= Theta(C_7) <= vartheta(C_7) = 3.3176672073940954`.  
**Honest Bottom Line:** **Neither Route A nor Route B yet completes an unconditional all-$r$ proof.** This document proves **4 exact new lemmas** (`Lemmas A1, A2, B1, B2`, all machine-verified to `1e-10..1e-16`), exposes **2 sharp obstructions** stopping naive lifts (`Obstruction A3`, verified directly on `H_5`, and the exponential `E_neg >= gamma^{-2r}` threshold in Route B), reduces each route to **one crisp, handwave-free `OPEN LEMMA`** (`OPEN LEMMA A-stab` and `OPEN LEMMA B-antiflat`), verifies `Gate G1` ($C_5$) explicitly on both, and specifies an immediate `< 30 s` falsifier suite for Chair A1.

---

## 0. Exact Verified Constants & Compliance with Known Kills

All constants below were computed directly in single-threaded Python (`-B -W error`):

| Constant | $C_7$ ($q = 7$) | $C_5$ ($q = 5$, `Gate G1`) |
|---|---:|---:|
| $\vartheta_q$ | `3.317667207394` | `2.236067977500` ($\sqrt{5}$) |
| $\bar\vartheta_q = q / \vartheta_q$ | `2.109916264175` | `2.236067977500` ($\sqrt{5}$) |
| $F_0(q) = \vartheta_q^2 / q$ | `1.572416528431` | `1.000000000000` |
| $\beta_0 = h_q(\pm 1) = (2\cos\tfrac{\pi}{q})^{-1}$ | `0.554958132087` | `0.618033988750` ($\phi^{-1}$) |
| $u_1 = \widehat{\mu}_q(\pm 1) = (1 + 2\beta_0\cos\tfrac{2\pi}{q})/\bar\vartheta_q$ | `0.801937735805` | **`0.618033988750` (`= beta_0`!)** |
| $u_2 = \widehat{\mu}_q(\pm 2)$ | `0.356895867892` | `0` |
| $a_1 = (1 - u_1)/u_1$ | `0.246979603717` | `0.618033988750` |
| $a_2 = (1 - u_2)/u_2$ | `1.801937735805` | N/A |
| $\ln(1/u_1),\; \ln(1/u_2)$ | `0.2207243103,\; 1.0303112263` | `0.4812118251` |

*(Note: Verified `u_1^(5) = beta_0^(5) = 0.618033988750` matches Step 16 `Thm 16-B3` verbatim; also note Step 15 line 22 erratum respected: true lower bound is $\bar\vartheta_q^k \le \vartheta'(G_S)$, NOT $\alpha_{\mathrm{tr}}(G_S)$.)*

**Known-Kill Compliance (0 revived):**
- `Kill 15-1` (signed $\mu$ without $\mu \ge 0$): **Respected** — Route B explicitly keeps $\mu \in \mathcal{P}(Z(S))$ ($\mu \ge 0$).
- `Kill 15-2` (low-degree dual ansatzes): **Respected** — zero polynomial/radial ansatzes.
- `Kill 15-3` (un-Edmondsed 2-block cuts): **Respected** — Route B explicitly assumes an Edmonds-optimal 3-block cut.
- `Kill 15-4` (unweighted Bochner Core-cliques): **Respected**.
- `Kill 15-5` (Layer-0-only / block-separable `DenseV` duals): **Respected**.
- `Kill 15-6` (1-block Cauchy–Davenport + Hausdorff–Young): **Respected**.
- `Step 14` ($L^2/L^4$ Hölder & unconstrained `Thm 13.4` tiling): **Respected** — Route B works directly in $L^1$ (`Thm 13.2`).
- `Step 12` (canonical `LU_share` decay $19.818^{-t}$): **Respected**.
- `Step 17 Thm 17.2` (Chebotarev floor $|\operatorname{supp}(\widehat{h})| \ge 5^n$): **Respected** — both routes work on full $\mathrm{Core}$ / full $\mathbb{F}_7^r$.

---

## 1. Route A — Lifting `Thm 16-B3` via `Thm 15.2` ($k = 1$) & Gibbs Measure $\pi$

Let $W = \ker(H) \le \mathbb{F}_7^n$ ($H \in \mathbb{F}_7^{r \times n}$) be any edge-free linear code with $|W| = 7^{n-r} = \vartheta_7^n e^{-\varepsilon n}$, dual $V = W^\perp = \mathrm{row}(H)$, partition function $Z := 1 + \Sigma_{\mathrm{Core}}(V) = e^{\varepsilon n}$, and canonical Gibbs law $\pi(\xi) := Z^{-1} w(\xi)$ on $\{0\} \cup \mathrm{Core}(V)$ (by `Thm 16-B1`, Lemmas A1 and A2 hold verbatim for all **nonlinear** codes and **tracial** projection families too).

For each coordinate $j \in [n]$, set $S = [n] \setminus \{j\}$ and recall $\nu_{\{j\}}(\eta) = \sum_{\xi \in \{0\}\cup\mathrm{Core}(V_S),\, \xi_j = \eta} w_S(\xi)$. Define the Gibbs coordinate marginals:
$$\pi_0(j) := \frac{\nu_{\{j\}}(0)}{Z} = \Pr_\pi(\xi_j = 0), \qquad \pi_k(j) := \frac{2 u_k \nu_{\{j\}}(k)}{Z} = \Pr_\pi(\xi_j = \pm k) \;\; (k=1,2),$$
and the normalized 1-boundary weight
$$\frac{p_3(j)}{2} := \frac{\nu_{\{j\}}(3)}{Z} = e^{-\varepsilon n} \sum_{\xi \in \partial_1^+(j)} w(\xi_{-j}), \qquad \partial_1^+(j) := \{\xi \in V : \xi_j = 3,\; \xi_{-j} \in \{0,\pm 1,\pm 2\}^{n-1}\}.$$

### Lemma A1 (Exact $k = 1$ Gibbs-Boundary Sandwich — `proved (written)`, verified `< 1e-13`)
For every $j \in [n]$, $\pi_0(j) + \pi_1(j) + \pi_2(j) = 1$, and:
$$\frac{p_3(j)}{2} \;=\; \beta_0 - \frac{a_1}{2}\,\pi_1(j) - \frac{a_2}{2}\,\pi_2(j) \qquad \bigl(a_1 = \tfrac{1-u_1}{u_1} = 0.24697960,\;\; a_2 = \tfrac{1-u_2}{u_2} = 1.80193774\bigr).$$
Consequently,
$$\beta_0 - 0.90096887\,\bigl(1 - \pi_0(j)\bigr) \;\le\; \frac{p_3(j)}{2} \;\le\; \beta_0 - 0.12348980\,\bigl(1 - \pi_0(j)\bigr).$$

*Proof.* By `Thm 15.2` at $k = 1$, $\sum_{\eta \in \mathbb{F}_7} \nu_{\{j\}}(\eta)(1 + 2t\cos\tfrac{2\pi\eta}{7}) \equiv \bar\vartheta_7 Z$ for all $t \in \mathbb{C}$. Evaluating at $t = 0$ and dividing by $Z$ gives $\pi_0(j) + \frac{\pi_1(j)}{u_1} + \frac{\pi_2(j)}{u_2} + p_3(j) = \bar\vartheta_7 = 1 + 2\beta_0$. Subtracting $\pi_0(j) + \pi_1(j) + \pi_2(j) = 1$ (the $t = \beta_0$ evaluation, equivalently the exact Core-Sum identity) gives
$$a_1\,\pi_1(j) + a_2\,\pi_2(j) + p_3(j) \;=\; 2\beta_0.$$
Dividing by $2$ yields the equality; since $0 < a_1 < a_2$ and $\pi_1(j), \pi_2(j) \ge 0$ sum to $1 - \pi_0(j)$, the two-sided sandwich follows immediately. $\square$

*Note:* On `H_5` ($H = \bigl[\begin{smallmatrix}1&0&1&1&3\\0&1&2&4&1\end{smallmatrix}\bigr]$), coordinates $j = 2, 3$ have $\pi_1(j) = 0$ and hit the **exact lower bound** (`margin_lb = 0.00000`), while `eq0`, `eq1`, and `eq_u` all vanish to `<= 8.9e-16`.

### Lemma A2 (Exact Gibbs-Entropy, Min-Entropy & Boundary-Size Law — `proved (written)`, verified `1.94e-16`)
Setting $\overline{\pi}_k := \frac{1}{n}\sum_{j=1}^n \pi_k(j)$ ($k = 0,1,2$):
1. $\displaystyle \frac{H(\pi)}{n} \;=\; \varepsilon + \ln(1/u_1)\,\overline{\pi}_1 + \ln(1/u_2)\,\overline{\pi}_2 \;=\; \varepsilon + 0.22072431\,\overline{\pi}_1 + 1.03031123\,\overline{\pi}_2$.
2. Because $u_1, u_2 \in (0, 1)$, $\max_{\xi} \pi(\xi) = \pi(0) = Z^{-1} = e^{-\varepsilon n}$, so $H_{\min}(\pi) = \varepsilon n$.
3. By `Thm 16-B3` ($\max_{\xi \in \partial_1^+(j)} w(\xi_{-j}) \le u_1 u_2 = 0.28620804$),
   $$\bigl|\partial_1^+(j)\bigr| \;\ge\; \frac{p_3(j)/2}{u_1 u_2}\,e^{\varepsilon n} \;=\; 3.49395921\,\frac{p_3(j)}{2}\,e^{\varepsilon n}.$$

*Proof.* (1) $-\ln \pi(\xi) = \ln Z + w_1(\xi)\ln(1/u_1) + w_2(\xi)\ln(1/u_2)$; take $\mathbb{E}_\pi[\cdot]/n$ and use $\ln Z = \varepsilon n$. (2) Immediate from $w(0) = 1 \ge w(\xi)$. (3) Divide $\sum_{\partial_1^+(j)} w(\xi_{-j}) = Z \cdot p_3(j)/2$ by $\max w(\xi_{-j}) \le u_1 u_2$. *(Verified on `H_5`: `H_1/5 = 0.13341883`, diff `1.94e-16`, `pi1_avg = 0.029329`, `pi2_avg = 0.092428`, `1 - pi0_avg = 0.121757`, `eps = 0.031716`.)* $\square$

### Gate `G1` ($C_5$) Verification for Route A
Over $\mathbb{F}_5$, $u_2 = 0$, $u_1^{(5)} = \beta_0^{(5)} = \frac{\sqrt{5}-1}{2} = 0.61803399$, and Lemma A1 collapses to the **exact equality**
$$\frac{p_2(j)}{2} \;=\; \beta_0^{(5)} - \frac{a_1^{(5)}}{2}\bigl(1 - \pi_0(j)\bigr) \;=\; 0.61803399 - 0.30901699\bigl(1 - \pi_0(j)\bigr).$$
At $\varepsilon = 0$ ($\pi_0 = 1$, attained by $C_5$ with $H = [1, 2]$ and $C_5^{\boxtimes 2m}$), `p_2(j)/2 = 0.61803399 = u_1^(5)` is saturated by a **1-dimensional** subspace (`xi = (1, 2)`), so `Thm 16-B3`'s `dim >= 3` premise never fires on $C_5$.

### Obstruction A3 — Exact Two Walls Blocking Naive $\varepsilon \to 0^+$ Lifting of `Thm 16-B3` (`proved (written)` + `H_5` counterexample)
1. **The $e^{\varepsilon n} \to \infty$ Wall:** In any sequence of codes with rate $\vartheta_7 - \delta$ (fixed $\varepsilon > 0$), $Z = e^{\varepsilon n} \to \infty$ exponentially, NOT $Z \to 1$. Hence `Thm 16-B3`'s hypothesis ($\mathrm{Core}(V) = \emptyset$, i.e. $Z = 1$) only holds directly when $\varepsilon n = o(1)$ (which rules out $|W| = (1 - o(1))\vartheta_7^n$, NOT $(\vartheta_7 - \delta)^n$).
2. **The Core-Contamination Wall (explicit `H_5` verification!):** On `H_5` ($n=5, r=2, \varepsilon = 0.031716, Z = E_5 = 1.171844$), even though **`1 - pi0_avg = 0.121757 < 0.174922 = (beta_0 - 0.397359)/0.900969`** and coordinates **`j = 0, 3, 4` have ZERO Core vectors with $\xi_j = 0$ (`core_j0 = 0.00000`)**, every single coordinate $j \in \{0..4\}$ achieves `dim(span(partial_1^+(j))) = 2` with `p_3(j)/2` **above** the `Thm 16-B3` ceiling `0.397359`:

| `H_5` coord $j$ | $\pi_0(j)$ | $\pi_1(j)$ | $\pi_2(j)$ | $p_3(j)/2$ | `dim span(d1+)` | `core_in_span` | `core_j0` | $\Phi_2(V_5, j)$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `0` | `0.85336` | `0.02221` | `0.12444` | `0.44010` | `2` | `0.17184` | `0.00000` | `0.44010` |
| `1` | `0.91557` | `0.06222` | `0.02221` | **`0.52727`** | `2` | `0.17184` | `0.07291` | **`0.52727`** |
| `2` | `0.91557` | `0.00000` | `0.08443` | `0.47889` | `2` | `0.17184` | `0.07291` | `0.47889` |
| `3` | `0.85336` | `0.00000` | `0.14664` | `0.42284` | `2` | `0.17184` | `0.00000` | `0.42284` |
| `4` | `0.85336` | `0.06222` | `0.08443` | `0.47121` | `2` | `0.17184` | `0.00000` | `0.47121` |

*(On `H_5`, `V_5` IS the entire 2D span of $\partial_1^+(j)$ at every $j$, so `core_in_span = E_5 - 1 = 0.171844` unlocks the extra weight above `0.397359` — and note **`max_j Phi_2(V_5, j) = 0.52727 < 0.554958 = beta_0`** with margin `0.02769`!)*

### Exact Single Remaining Missing Lemma for Route A (`OPEN LEMMA A-stab`)
> **`OPEN LEMMA A-stab` (`conjecture`):** For every 2D subspace $U \le \mathbb{F}_7^n$ and every coordinate $j \in [n]$, define the Core-normalized 1-boundary ratio
> $$\Phi_2(U, j) \;:=\; \frac{\sum_{\xi \in U,\; \xi_j = 3} w(\xi_{-j})}{1 + \sum_{\xi \in U \cap \mathrm{Core}} w(\xi)}.$$
> **Part 1 (Sharp $C_7$ vs. $C_5$ Stability):** Does there exist a universal constant $c_2 > 0$ (e.g., `beta_0 - 0.52727 = 0.02769`?) such that $\sup_{n, U\text{ 2D}, j} \Phi_2(U, j) \le \beta_0 - c_2 < \beta_0$? *(On $C_5$, 1D hits $\beta_0^{(5)}$ identically — **exact `Gate G1` separation!**)*  
> **Part 2 (Asymptotic Lifting Gap):** Even if Part 1 holds, proving $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$ from Route A additionally requires ruling out **Case 2** ($\overline{\pi}_1 + \overline{\pi}_2 \ge c > 0$, where $\mathrm{span}(\partial_1^+(j))$ can have dimension $\ge 3$ and $H(\pi)/n \ge 0.2207\,c > 0$, exactly like `H_5^{\oplus t}` and `I_367`) AND ruling out **Case 1** ($\overline{\pi}_0 \to 1$, $\varepsilon n \to \infty$, where $H(\pi)/n = o(1)$ forces $\pi$ to concentrate on $e^{o(n)}$ Core vectors inside the subspace $V$). **Part 1 alone is NOT yet sufficient to prove $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$ without a matroid/subspace-packing bound in dimension $\ge 3$.**

---

## 2. Route B — `Thm 13.2` (`K = 2` Core-$L^1$) Random-Variable Duality & Two-Pole Geometry

Let $S \subseteq [n]$ be an **Edmonds-optimal** $2r$-column full-rank cut (`Kill 15-3`) with dual $V_S = \mathrm{row}(H_S)$, Core probability measure $p(\xi) := w(\xi)/(F_0^r - 1)$ on $\mathrm{Core}(V_S)$ ($\Sigma_{\mathrm{Core}}(V_S) = F_0^r - 1$), and hole set $Z(S)$. For any $\mu \in \mathcal{P}(Z(S))$, define the zero-hole-dual random variable
$$Y_\mu(\xi) \;:=\; -(F_0^r - 1)\,\widehat{\mu}(\xi) \qquad \bigl(\xi \in \mathrm{Core}(V_S)\bigr).$$
Because $f_0^{(S)}(0) = 1$, $f_0^{(S)}|_{Z(S)} \equiv 0$, and $\widehat{f_0^{(S)}}(\xi) = \bar\vartheta_7^{2r} w(\xi)$, Parseval gives $\sum_{\xi \in \{0\}\cup\mathrm{Core}} w(\xi)\widehat{\mu}(\xi) = F_0^r \sum_z f_0^{(S)}(z)\mu(z) = 0$, hence **$\mathbb{E}_p[Y_\mu] = +1$ identically**.

### Lemma B1 (Exact `K = 2` Anti-Flattening Reformulation of `Thm 13.2` — `proved (written)`, verified on `M_H5` to `1e-6`)
For every cut $S$ with $|Z(S)| > 0$:
$$\frac{\vartheta'_{\mathrm{Core}, K=2}(G_S) - 1}{F_0^r - 1} \;=\; \max_{\mu \in \mathcal{P}(Z(S))}\;\max_{\alpha > 0} \;\frac{1 - 2\,\mathbb{E}_p\!\bigl[(Y_\mu - \alpha)_+\bigr]}{\alpha} \;=\; \max_{\mu \in \mathcal{P}(Z(S))}\;\max_{\alpha > 0} \left(1 - \frac{\mathbb{E}_p\bigl[\,|Y_\mu - \alpha|\,\bigr]}{\alpha}\right).$$
Hence defining $D(\mu) := \inf_{\alpha > 0} \frac{\mathbb{E}_p[|Y_\mu - \alpha|]}{\alpha} \in [0, 1]$,
$$\vartheta'_{\mathrm{Core}, K=2}(G_S) \;\le\; \gamma^r F_0^r \quad\Longleftarrow\quad \forall\,\mu \in \mathcal{P}(Z(S)),\;\forall\,\alpha \in (0, \gamma^{-r}):\;\; \mathbb{E}_p\!\bigl[(Y_\mu - \alpha)_+\bigr] \;\ge\; \frac{1 - \alpha \gamma^r}{2} \quad \bigl(\iff D(\mu) \ge 1 - \gamma^r\bigr).$$

*Proof.* Parameterize every feasible $g \ge 0$ with $g(0) = 1$ and $\operatorname{supp}(g) \subseteq \{0\}\cup Z(S)$ as $g = \delta_0 + M\mu$ ($M \ge 0$, $\mu \in \mathcal{P}(Z(S))$). Then $\widehat{g}(\xi) = 1 + M\widehat{\mu}(\xi) = 1 - \tau Y_\mu(\xi)$ with $\tau := M/(F_0^r - 1)$. Using $|t| = t + 2(-t)_+$ and $\mathbb{E}_p[Y_\mu] = 1$:
$$\frac{1}{F_0^r - 1}\sum_{\xi \in \mathrm{Core}} w(\xi)\,|\widehat{g}(\xi)| \;=\; (1 - \tau) + 2\,\mathbb{E}_p\!\bigl[(\tau Y_\mu - 1)_+\bigr].$$
Subtracting from $F_0^r = 1 + (F_0^r - 1)$ in `Thm 13.2` yields
$$\frac{\vartheta'_{\mathrm{Core}, K=2}(G_S) - 1}{F_0^r - 1} \;=\; \max_{\mu \in \mathcal{P}(Z(S)),\, \tau > 0} \Bigl(\tau - 2\,\mathbb{E}_p\!\bigl[(\tau Y_\mu - 1)_+\bigr]\Bigr).$$
(The $\tau = 0$ limit gives $0$.) Substituting $\alpha := 1/\tau > 0$ gives the first identity. Applying $2(Y - \alpha)_+ = |Y - \alpha| + (Y - \alpha)$ and $\mathbb{E}_p[Y_\mu] = 1$ yields $1 - 2\mathbb{E}_p[(Y_\mu - \alpha)_+] = \alpha - \mathbb{E}_p[|Y_\mu - \alpha|]$, giving the second identity. Finally, for $\alpha \ge \gamma^{-r}$, $(1 - 2\mathbb{E}_p[(Y_\mu - \alpha)_+])/\alpha \le 1/\alpha \le \gamma^r$ automatically, so the bound only needs $\alpha \in (0, \gamma^{-r})$. $\square$

*Exact Verification on `M_H5` (`r=2, |Z|=8, |Core|=10, F_0^2 = 2.472494`):* Uniform $\mu$ on $Z(M_{H_5})$ gives $\mathbb{E}_p[Y_\mu] = 1.0000000000$, $Y_\mu \in [-0.918085, 1.326671]$, $\mathbb{E}_p[Y_\mu^2] = 1.381468$, $\max_\alpha (1 - 2\mathbb{E}_p[(Y_\mu-\alpha)_+])/\alpha = \mathbf{0.753766}$ at $\alpha^* = 1.326671 = \max Y_\mu$, yielding $\vartheta'_{\mathrm{Core}, K=2} = 1 + 1.472494 \times 0.753766 = \mathbf{2.109916 = \bar\vartheta_7}$ **exact**! (Antipodal pair `{(3,1),(4,6)}` gives `2.108981`.)

*Why `Kill 15-1` is respected cleanly:* Without $\mu \ge 0$, when $|Z| \ge |\mathrm{Core}|$, signed $\mu$ achieves $Y_\mu \equiv +1$ identically on $\mathrm{Core}$, giving $\mathbb{E}_p[(1 - 1)_+] = 0$ and $D(\mu) = 0$ at $\alpha = 1$. Lemma B1 **strictly requires $\mu \in \mathcal{P}(Z(S))$ ($\mu \ge 0$)**!

### Lemma B2 (Exact Parseval Variance & `Thm B5` / `E_neg` Reality Check — `proved (written)`, verified `4.44e-16`)
For every $\mu \in \mathcal{P}(Z(S))$,
$$\mathbb{E}_p\bigl[Y_\mu^2\bigr] \;=\; (F_0^r - 1)\bigl(F_0^r\,\mu^\top f_0^{(S)} \mu - 1\bigr) \;\ge\; (F_0^r - 1)\!\left(\frac{F_0^r}{|Z(S)|} - 1\right) \;\ge\; (F_0^r - 1)\!\left(\bar\vartheta_7^{-2r}\,\frac{1 + R_2(V_S)}{R_2(V_S)} - 1\right).$$

*Proof.* By Parseval, $\sum_{\{0\}\cup\mathrm{Core}} w(\xi)|\widehat{\mu}(\xi)|^2 = \frac{7^r}{\bar\vartheta_7^{2r}} \mu^\top f_0^{(S)}\mu = F_0^r\,\mu^\top f_0^{(S)}\mu$. Subtracting the $\xi = 0$ term ($1$) and multiplying by $(F_0^r - 1)$ gives the equality (verified on `M_H5`: `1.9381826732` vs `1.9381826732`, diff `4.44e-16`, `mu^T f_0 mu = 0.783898 = 6.2712 * ||mu||_2^2`). Since $f_0^{(S)} \ge 0$ and $f_0^{(S)}(0) = 1$, $\mu^\top f_0^{(S)} \mu \ge \|\mu\|_2^2 \ge 1/|Z(S)|$. Applying `Thm B5` ($|Z(S)|/7^r \le R_2/(1+R_2)$) and $F_0^r / 7^r = \bar\vartheta_7^{-2r}$ yields the final inequality. $\square$

*Two Crucial Structural Diagnostics from Lemma B2:*
1. **Why `Thm 15.1` (`E_neg`) alone cannot give an exponential rate without exponential growth:** In `Thm 15.1`, $\vartheta'(G_S) \le 1 + (F_0^r - 1)/\sqrt{E_{\mathrm{neg}}(S)}$. Achieving $\vartheta'(G_S) \le \gamma^r F_0^r$ ($\gamma < 1$) requires **$E_{\mathrm{neg}}(S) \ge \gamma^{-2r}$** (exponential in $r$!), NOT $E_{\mathrm{neg}}(S) \ge 1.1$ (`Kill 15-3`). By contrast, `Thm 13.2` (`K = 2`, Lemma B1) **already decays exponentially** across all tested `r = 2..8` benchmarks (`M_H5^4`: `0.5303 F_0^8`, `rt = 0.9238`; `Y8_neg`: `0.5055 F_0^8`, `rt = 0.9183`).
2. **Why bare `Thm B5` (`||mu||_2^2 >= 1/|Z|`) does NOT close the low-$R_2$ Dual-Bohr pole:** On `Y6_neg` (`|Z|=612, F_0^6=15.115`), $F_0^6/|Z| = 0.0247 < 1$ (and on `M_H5`, $F_0^2/|Z| = 0.309 < 1$ because the off-diagonal term adds `5.27x`!). Furthermore, for $Y_\mu$ with $\mathbb{E}_p[Y_\mu] = 1$, **small** $\mathrm{Var}_p(Y_\mu)$ is the adversary (approaching $Y_\mu \equiv 1$): beating $\gamma^r$ requires a **lower bound on the upper tail** $\mathbb{E}_p[(Y_\mu - \alpha)_+]$ for $\alpha \in [1, \gamma^{-r}]$, NOT an upper bound on $\mathrm{Var}_p(Y_\mu)$.

### Gate `G1` ($C_5$) Verification for Route B
On $C_5$ (and $C_5^{\boxtimes 2m}$): $F_0(C_5) = 1.0$, $\Sigma_{\mathrm{Core}} = 0$, $Z(S) = \emptyset$, $\mathcal{P}(Z(S)) = \emptyset$. Therefore `Thm 13.2` returns $\vartheta'_{\mathrm{Core}, K=2}(G_S) = 1.000000$ identically (zero false kill of $\Theta_{\mathrm{lin}}(C_5) = \sqrt{5}$).

### Exact Single Remaining Missing Lemma for Route B (`OPEN LEMMA B-antiflat`)
> **`OPEN LEMMA B-antiflat` (`conjecture`):** There exist constants $\gamma \in (0, 1)$ and $\delta > 0$ such that for every edge-free $H \in \mathbb{F}_7^{r \times (2r + m_3)}$ with $m_3 \ge (\rho^* - \delta)r$ ($\rho^* = 0.60619391$) and an Edmonds-optimal $2r$-column cut $S \subseteq [n]$, every probability measure $\mu \in \mathcal{P}(Z(S))$ obeys
> $$D(\mu) \;:=\; \inf_{\alpha > 0} \frac{\mathbb{E}_p\bigl[\,|Y_\mu - \alpha|\,\bigr]}{\alpha} \;\ge\; 1 - \gamma^r, \qquad \text{where } Y_\mu = -(F_0^r - 1)\widehat{\mu},\;\; p = \frac{w}{F_0^r - 1}.$$
> **Equivalently (two-pole split via `Thm B5`):**
> - *Low-$R_2$ Dual-Bohr pole* ($R_2(V_S) \le c_0$, e.g. `Y6_neg: R_2=0.299`, `Y8_neg: R_2=0.348`): prove $D(\mu) \ge 1 - \gamma_1^r$ using small hole density $|Z(S)|/7^r \le R_2/(1+R_2)$ + nonnegativity $\mu \ge 0$ (which forces large $\mu^\top f_0^{(S)} \mu$ or high-magnitude oscillations in $\widehat{\mu}$ on $\mathrm{Core}(V_S)$ — beating the `6.27x` off-diagonal loss noted in Lemma B2).
> - *High-$R_2$ coloop/block pole* ($R_2(V_S) > c_0$, e.g. `M_H5^4: R_2=4.957`): prove $D(\mu) \ge 1 - \gamma_2^r$ (matching `M_H5^{\oplus t}`'s exact $1 - D(\mu^*) = (\bar\vartheta_7 / F_0^2)^t = 0.853356^t$, `rt = 0.9238`)!

---

## 3. Immediate `< 30 s` Falsifier Script Spec for Chair A1

Run strictly single-threaded (`OMP_NUM_THREADS=1 ... /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`, dense `N <= 343`, `< 80 MB` RAM) on benchmarks **`C_5`**, **`M_H5`** (`r=2`), **`H_5`** (`n=5, r=2`), **`S41-11` Edmonds `[2,6]`** (`r=4`), **`th_219` Edmonds `[0,3,10]`** (`r=6`), and **`Y6_neg`** (`r=6`):

1. **Test 1 — `OPEN LEMMA A-stab` ($\Phi_2(U, j)$):**
   - For each code (`C_5`, `H_5`, `S41-11`, `th_219`, `Y6_neg`), iterate over coordinates $j$ and sample/enumerate 2D subspaces $U \le V$ with $\partial_1^+(j) \cap U \ne \emptyset$. Compute $\Phi_2(U, j) = \frac{\sum_{\xi \in U,\,\xi_j=3} w(\xi_{-j})}{1 + \sum_{\xi \in U \cap \mathrm{Core}} w(\xi)}$.
   - **Pass/Fail:** `C_5` (`1D`) **must** hit exact `0.61803399 == beta_0^(5)`. On $C_7$, check whether `max Phi_2(U, j)` ever exceeds `0.52727` (`H_5`) or breaks `0.554958 = beta_0` (a single `Phi_2 >= beta_0` falsifies Part 1 of `OPEN LEMMA A-stab`!).
2. **Test 2 — `OPEN LEMMA B-antiflat` ($D(\mu^*)$, $\alpha^*$, $\mathrm{Var}_p(Y_{\mu^*})$, and `1 - D` scaling):**
   - On `M_H5`, `S41-11 [2,6]`, `th_219 [0,3,10]`, `Y6_neg`, solve `Thm 13.2` (`K=2`) to extract $g^* = \delta_0 + M^* \mu^*$ and compute exact $\alpha^* = (F_0^r - 1)/M^*$, $D(\mu^*) = \inf_\alpha \mathbb{E}_p[|Y_{\mu^*} - \alpha|]/\alpha$, $\mathbb{E}_p[(Y_{\mu^*} - 1)_+]$, $\mathrm{Var}_p(Y_{\mu^*})$, $\frac{\max_{\mathrm{Core}} Y_{\mu^*}}{\alpha^*}$, and $\frac{(\mu^*)^\top f_0^{(S)} \mu^*}{\|\mu^*\|_2^2}$.
   - **Key diagnostic:** Verify whether $\alpha^* = \max_{\mathrm{Core}} Y_{\mu^*}$ (as on `M_H5`!) holds on `S41-11 [2,6]`, `th_219 [0,3,10]`, and `Y6_neg` (if yes, `Thm 13.2` reduces identically to `Thm 13.1` core-minimax $\min_\mu \max_{\mathrm{Core}} (-\widehat{\mu}(\xi))$, explaining the `100%` exact matches in Step 13!). Track $(1 - D(\mu^*))^{1/r}$ and $\mathbb{E}_p[Y_{\mu^*}^2]^{1/r}$ vs. $R_2(V_S)^{1/r}$.
3. **Test 3 — Route A Case-1 vs. Case-2 Diagnostic:**
   - Compute exact $(\pi_0(j), \pi_1(j), \pi_2(j), p_3(j)/2, H(\pi)/n, H_2(\pi)/n, \varepsilon)$ across `C_5`, `H_5`, `S41-11`, `th_219`, `Y6_neg`; assert Lemma A1 and A2 to `< 1e-12`, and test whether `H_5`'s lower-bound saturation ($\pi_1(j) = 0$) persists on near-`C23` codes (and check `2\varepsilon` vs. $H_2(\pi)/n$).

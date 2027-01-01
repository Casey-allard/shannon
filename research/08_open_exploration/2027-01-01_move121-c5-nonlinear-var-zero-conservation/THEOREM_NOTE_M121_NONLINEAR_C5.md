# Theorem Note — Nonlinear `Var(phi) + 5 Var(Z_0) = 8m/5`, Exhaustive $C_5^{\boxtimes 4}$ Census & Sub-Maximum Phase Transitions (`Move 121`)

**Status:** `proved (written)` (**Theorem 121.1**, **Theorem 121.2**) and `computer-assisted (exact arithmetic)` (**Theorem 121.3**), verified by [`checks/check_m121_c5_nonlinear.py`](checks/check_m121_c5_nonlinear.py) (`exit 0` under `-W error`, `88.87s`).  
**Builds on:** [`Move 120`](../2027-01-01_move120-c5-qt-smooth-peak-vs-kink/THEOREM_NOTE_C5_QT_KINK.md) (**Theorem 120.1**, **Theorem 120.2**, **Conjecture 120.3**).

---

## 1. Theorem 121.1 — Exact Nonlinear Conservation Law & Strict Positivity of `Var(Z_0)` (`proved (written)`)

Let $\varphi = \frac{1+\sqrt{5}}{2}$, $M_5 = I + (\varphi - 1) A_{C_5}$, and let $\tau$ be the nontrivial Galois automorphism of $\mathbb{Q}(\sqrt{5})$ ($\sqrt{5} \mapsto -\sqrt{5}$), so $\tau(M_5) = I - \varphi A_{C_5}$. Define on $\mathbb{Z}_5$:
$$c_1(x) := 2\cos\!\Big(\frac{2\pi x}{5}\Big), \quad c_2(x) := 2\cos\!\Big(\frac{4\pi x}{5}\Big), \quad \phi_1(x) := \frac{c_1(x) - c_2(x)}{\sqrt{5}} \in \{-1, 0, +1\},$$
and on $\mathbb{Z}_5^m$ ($m = 2k$):
$$C_1(x) := \sum_{j=1}^m c_1(x_j), \quad C_2(x) := \sum_{j=1}^m c_2(x_j), \quad \phi(x) := \sum_{j=1}^m \phi_1(x_j), \quad Z_0(x) := |\{j : x_j = 0\}|.$$

> **Theorem 121.1.** For **every** integer $k \ge 1$ and **every** (linear or arbitrarily nonlinear) independent set $S \subseteq C_5^{\boxtimes 2k}$ of maximum size $|S| = 5^k$ (with $m = 2k$):
> 1. **Exact Galois constant-potential law:** Both $M_5^{\otimes m} \mathbf{1}_S = \mathbf{1}$ and $\tau(M_5)^{\otimes m} \mathbf{1}_S = \mathbf{1}$ hold identically on $\mathbb{Z}_5^m$ (equivalently, $(2M_5)^{\otimes m} = R_m + \sqrt{5} Q_m$ satisfies $R_m \mathbf{1}_S = 2^m \mathbf{1}$ and $Q_m \mathbf{1}_S = \mathbf{0}$ in $\mathbb{Z}^{5^m}$).
> 2. **Fourier-zero vanishing & uniform marginals:** Every coordinate $x_j$ is uniformly distributed on $\mathbb{Z}_5$ under $x \sim \mathrm{Unif}(S)$, and $\widehat{\mathbf{1}_S}(\xi) = 0$ for every nonzero frequency $\xi \in (\{0, 1, 4\}^m \cup \{0, 2, 3\}^m) \setminus \{0\}$.
> 3. **Exact variance conservation law:**
>    $$\operatorname{Var}_{x \sim \mathrm{Unif}(S)}(\phi(x)) \;+\; 5 \operatorname{Var}_{x \sim \mathrm{Unif}(S)}(Z_0(x)) \;=\; \frac{8}{5}\, m.$$
> 4. **Strict positivity (unconditional strict cap):** $\operatorname{Var}_S(Z_0) > 0$, hence strictly
>    $$\operatorname{Var}_{x \sim \mathrm{Unif}(S)}(\phi(x)) \;<\; \frac{8}{5}\, m \qquad \text{(cannot hit } c_\lambda = \tfrac{1}{5}\text{ for any finite } k\text{!)}.$$
> 5. **Exact reformulation of Conjecture 120.3:** Conjecture 120.3 ($\operatorname{Var}_S(\phi) \le (\frac{8}{5} - \varepsilon) m$ uniformly in $k$) is **logically equivalent** to the linear-in-$m$ zero-count anti-concentration law $\operatorname{Var}_S(Z_0) \ge c_0 m$ (with $c_0 = \varepsilon / 5 > 0$; candidate sharp constant $c_0 = 3/25 = 0.12$ matching $I_1^{\times k}$).

**Proof.**
1. Using $c_1(1) = \varphi - 1$ and $c_2(1) = -\varphi$, the circulant eigenvalues of $M_5 = I + (\varphi - 1) A_{C_5}$ are:
   $$\mu_0 = 1 + 2(\varphi - 1) = \sqrt{5}, \qquad \mu_{\pm 1} = 1 + (\varphi - 1)^2 = 3 - \varphi > 0, \qquad \mu_{\pm 2} = 1 - (\varphi - 1)\varphi = 0.$$
   Hence $M_5^{\otimes m} \succeq 0$ has eigenvalue $5^{m/2}$ on $\mathbf{1}$ and nonnegative eigenvalues on $\mathbf{1}^\perp$, so $M_5^{\otimes m} - 5^{-m/2}\mathbf{1}\mathbf{1}^\top \succeq 0$. By Schur complements, the block matrix
   $$Z^* := \begin{pmatrix} 5^{m/2} & -\mathbf{1}^\top \\ -\mathbf{1} & M_5^{\otimes m} \end{pmatrix} \succeq 0.$$
   For any independent set $S \subseteq C_5^{\boxtimes m}$ of size $|S| = 5^{m/2}$, the rank-1 PSD matrix $X_S := \begin{pmatrix} 1 \\ \mathbf{1}_S \end{pmatrix}\begin{pmatrix} 1 & \mathbf{1}_S^\top \end{pmatrix} \succeq 0$ satisfies $\mathbf{1}_S^\top M_5^{\otimes m} \mathbf{1}_S = |S| = 5^{m/2}$ (since $M_5(u, u) = 1$ and $M_5(u, v) = 0$ on edges of $C_5$). Thus
   $$\langle Z^*, X_S \rangle = 5^{m/2} - 2 \mathbf{1}^\top \mathbf{1}_S + \mathbf{1}_S^\top M_5^{\otimes m} \mathbf{1}_S = 5^{m/2} - 2\cdot 5^{m/2} + 5^{m/2} = 0.$$
   Since $Z^*, X_S \succeq 0$, we obtain $Z^* X_S = 0$; reading the bottom-left block yields
   $$-\mathbf{1} + M_5^{\otimes m} \mathbf{1}_S = \mathbf{0} \implies M_5^{\otimes m} \mathbf{1}_S = \mathbf{1}.$$
   Applying $\tau \in \mathrm{Gal}(\mathbb{Q}(\sqrt{5})/\mathbb{Q})$ (fixing the rational vectors $\mathbf{1}_S, \mathbf{1}$) immediately yields $\tau(M_5)^{\otimes m} \mathbf{1}_S = \mathbf{1}$.
2. Because $\widehat{M_5}(0) = \sqrt{5}$, $\widehat{M_5}(\pm 1) = 3 - \varphi \neq 0$, and $\widehat{M_5}(\pm 2) = 0$, the identity $M_5^{\otimes m} \mathbf{1}_S = \mathbf{1}$ forces $\widehat{\mathbf{1}_S}(\xi) = 0$ for all nonzero $\xi \in \{0, 1, 4\}^m \setminus \{0\}$. Similarly, $\tau(M_5) = I - \varphi A_{C_5}$ has eigenvalues $\widehat{\tau(M_5)}(0) = -\sqrt{5} \neq 0$, $\widehat{\tau(M_5)}(\pm 1) = 0$, and $\widehat{\tau(M_5)}(\pm 2) = 2 + \varphi \neq 0$, so $\tau(M_5)^{\otimes m}\mathbf{1}_S = \mathbf{1}$ forces $\widehat{\mathbf{1}_S}(\xi) = 0$ for all nonzero $\xi \in \{0, 2, 3\}^m \setminus \{0\}$. In particular, all weight-1 characters vanish, so every coordinate $x_j$ is uniform on $\mathbb{Z}_5$, giving $\mathbb{E}_S[\phi] = 0$ and $\mathbb{E}_S[Z_0] = m/5$.
3. On $\mathbb{Z}_5$, $c_1(x) + c_2(x) = 5\mathbf{1}_{x=0} - 1$ and $c_1(x) - c_2(x) = \sqrt{5}\,\phi_1(x)$. Summing over $j = 1, \dots, m$ yields:
   $$C_1 + C_2 = 5 Z_0 - m, \qquad C_1 - C_2 = \sqrt{5}\,\phi.$$
   By the parallelogram law, $5\phi^2 + (5 Z_0 - m)^2 = 2(C_1^2 + C_2^2)$. Expanding $C_1^2 = \sum_j c_1(x_j)^2 + 2\sum_{i < j} c_1(x_i) c_1(x_j)$: every cross term $c_1(x_i) c_1(x_j)$ is a linear combination of characters supported on $\{0, 1, 4\}^m \setminus \{0\}$, so its expectation vanishes identically! Similarly, every cross term $c_2(x_i) c_2(x_j)$ lives in $\{0, 2, 3\}^m \setminus \{0\}$ and vanishes identically. Since $\mathbb{E}[c_1(x_j)^2] = \mathbb{E}[c_2(x_j)^2] = 2$, we obtain $\mathbb{E}_S[C_1^2] = \mathbb{E}_S[C_2^2] = 2m$, and therefore
   $$5\operatorname{Var}_S(\phi) + 25\operatorname{Var}_S(Z_0) = 2(2m + 2m) = 8m \implies \operatorname{Var}_S(\phi) + 5\operatorname{Var}_S(Z_0) = \frac{8}{5} m.$$
4. Evaluate $(M_5^{\otimes m} \mathbf{1}_S)_0 = 1$: since $M_5(0, 0) = 1$, $M_5(0, \pm 1) = \varphi - 1$, and $M_5(0, \pm 2) = 0$,
   $$\sum_{x \in S \cap \{0, 1, 4\}^m} (\varphi - 1)^{m - Z_0(x)} \;=\; 1.$$
   If $\operatorname{Var}_S(Z_0) = 0$, then $Z_0(x) \equiv m/5$ for all $x \in S$ (forcing $5 \mid m$, so $r := 4m/5$ is a positive integer), giving $N_0 \cdot (\varphi - 1)^r = 1$ for an integer $N_0 = |S \cap \{0, 1, 4\}^m|$. Since $\varphi - 1 = \varphi^{-1}$, its conjugate satisfies $|\tau(\varphi^{-r})| = \varphi^r > 1 > \varphi^{-r}$, so $\varphi^{-r} \notin \mathbb{Q}$ for every integer $r \ge 1$. Thus $N_0 \varphi^{-r} = 1$ is impossible. Hence $\operatorname{Var}_S(Z_0) > 0$ strictly.
5. Immediate from $\operatorname{Var}_S(\phi) = \frac{8}{5} m - 5\operatorname{Var}_S(Z_0)$. $\blacksquare$

*(Note: Verified to exact integer precision `R_m z = 2^m`, `Q_m z = 0`, and `< 1e-10` on all `10` max `5`-ISs of $C_5^2$, `I_1 × I_4`, and nonlinear keyed-flat `s=a^2, r=a^3` in `checks/check_m121_c5_nonlinear.py` Part 1!)*

---

## 2. Theorem 121.2 — Duplicate-Column Sub-Rate Barrier for Shifted Linear $[m, r]_5$ Codes (`proved (written)`)

> **Theorem 121.2.** Let $S_0 + s_0 \subseteq C_5^{\boxtimes m_0}$ be any shifted linear $[m_0, r]_5$ independent set (with baseline normalized MGF rate $R_0 = \frac{1}{m_0}\log\sum_{x \in S_0+s_0} e^{\eta\phi(x)}$). Adding $D \ge 1$ duplicate copies of existing coordinates produces a shifted linear $[m_0 + D, r]_5$ independent set $S + s$. Since $\phi_1 \le 1$, each duplicate coordinate increases $\eta\phi(x)$ by at most $\eta$, so
> $$\frac{1}{m_0 + D}\log\sum_{x \in S + s} e^{\eta \phi(x)} \;\le\; \frac{m_0 R_0 + \eta D}{m_0 + D}.$$
> Hence whenever $\eta \le R_0$ (in particular, for all $\eta \le \frac{\log 5}{2} = 0.804718956$ against any baseline achieving $R_0 \ge \frac{\log 5}{2}$), duplicate columns cannot improve the normalized MGF rate (and strictly lower it whenever $\eta < R_0$).

Verified numerically on $B_a = \{(u, \dots, u, 2u+1) : u \in \mathbb{Z}_5\} \subset C_5^{\boxtimes(a+1)}$ for $a \in \{1, 2, 3, 5, 10, 50\}$ and $\eta \in \{0.01, 0.05, 0.1, 0.2, 0.4, 0.6, 0.8\}$ (`checks/check_m121_c5_nonlinear.py` Part 5): every $a \ge 2$ strictly trails $I_1$ for all $\eta \le 0.8$. $\blacksquare$

---

## 3. Theorem 121.3 — Complete Zero-Truncation Census of ALL `25,144` `25`-ISs of $C_5^{\boxtimes 4}$ (`computer-assisted (exact arithmetic)`)

By Move 93/94's zero-truncation theorem (`canonical_orbs = 14,224`, `fibered_orbs = 864`, `p1_nonfib_sols = 0`, `truncated_orbits = 0`), every `25`-IS of $C_5^{\boxtimes 4}$ (up to $D_5^4 \rtimes S_4$ fixing a word) extends one of the `864` fibered slice-0 orbits in $C_5^{\boxtimes 3}$. Our single-threaded C99 `bits625` engine (`checks/check_m121_c5_nonlinear.py` Part 2, `1.61s`, `31,164,799` nodes, `truncated = 0`) visits **all `25,144` `25`-ISs** (including **all `2,330` switched nonlinear `25`-ISs**) and evaluates **all `625` shifts** (`15,715,000` shifted codes):

- **Global max $\operatorname{Var}_S(\phi)$:** **`S2 = 100` $\implies$ $\operatorname{Var}_S(\phi) = 4.000000$, $\operatorname{Var}_S(Z_0) = 0.480000$**, **`count(S2 > 100) = 0`**, attained by `is_affine = True` (`I_1 × I_4`).
- **Global max MGF rate $\frac{1}{4}\log\sum e^{\eta \phi}$:** Matches $I_1 \times I_4$ at every $\eta \in \{0.05, 0.10, 0.20, 0.50\}$ (`diff = +0.00e+00`, `1.11e-16`; no code beats $I_1 \times I_4$):
  - `eta = 0.05`: `opt = 0.80596828`, `I1xI4 = 0.80596828`, `log_theta_w = 0.80776096` (`aff = True`).
  - `eta = 0.10`: `opt = 0.80970817`, `I1xI4 = 0.80970817`, `log_theta_w = 0.81858950` (`aff = False` — 1-ULP float-order tie with a switched IS sharing the same $\phi$-multiset).
  - `eta = 0.20`: `opt = 0.82454833`, `I1xI4 = 0.82454833`, `log_theta_w = 0.89314718` (`aff = False`, `+1.11e-16` tie).
  - `eta = 0.50`: `opt = 0.92355082`, `I1xI4 = 0.92355082`, `log_theta_w = 1.19314718` (`aff = False`, `+0.00e+00` tie).
- Double-check on Move 94's `5` extreme switched witnesses (`× 625` shifts): max $\operatorname{Var}(\phi) = 4.000000$.

---

## 4. Exact Calibration Findings (Parts 2C, 3, 4)

### 4.1 Fixed-Face $\mathrm{TH}(C_5^m) \cap \{\sum d = 5^{m/2}\}$ vs. Continuous Lovász Deformation (`Part 2C`, `numerical`)
- `m = 1`: $\mathbb{E}_U[\phi_1^2] = 0.800000$ vs. finite-difference $\frac{d^2}{d\eta^2}\log\vartheta_w(C_5; e^{\eta\phi_1})\big|_{\eta=0} = 2.219683$ (ratio `2.7746`). *(Note: $\vartheta_w(C_5; e^{\eta\phi_1})$ uses $\eta\phi_1$, not $Q_t$'s dual slope $c_\lambda = 1/5$, and gains curvature from continuous first-order deformation $d'(0)$ inside $\mathrm{TH}(C_5)$.)*
- `m = 2`: On the fixed face $\mathrm{TH}(C_5^2) \cap \{\sum d = 5\}$ (`CLARABEL`, `tol = 1e-7`, `optimal`):
  $$\max_d \mathbb{E}_d[\phi^2] = 2.30416902 \;\; (1.152085/\mathrm{coord} < 1.6), \qquad \min_d \mathbb{E}_d[(Z_0 - 0.4)^2] = 0.23999692 \;\; (\text{exact } I_1 \text{ value } 0.24).$$

### 4.2 Finite-$\eta$ Higher-Cumulant Audit (`Part 3`, `computer-assisted` / `numerical`)
- **All `88 × 625` shifted linear `[4, 2]_5` ISs:** Line-count distribution `[(2, 8), (3, 80)]`; all `3,200` shifts with $\operatorname{Var}(\phi) = 4.0$ have `n_lines = 2` (products), $\mathbb{E}[\phi^3] = 0.0000$, and $\kappa_4 = -10.4000$. Non-product (`n_lines = 3`) codes strictly trail $I_1 \times I_4$ at every $\eta \in \{0.05, 0.10, 0.20, 0.40, 0.60, 0.80, 1.00\}$ (gap `-1.13e-04` to `-3.09e-03`).
- **Sampled `81` linear `[6, 3]_5` ISs (`80` non-product, `n_lines >= 4`):** Max non-product $\operatorname{Var}(\phi) = 5.600000 < 6.0$; strictly trail $I_1^{\times 3}$ at every $\eta \in \{0.05, 0.10, 0.20, 0.50\}$ (gap `-7.51e-05` to `-2.06e-03`).

### 4.3 Sub-Maximum IS Phase Transitions (`Part 4`, `computer-assisted (exact arithmetic)`)
- **4A (`exp(eta * phi)` unconstrained `HiGHS` MILP on `m = 2, 3` + `m = 4` at `eta = 0.5, 1.0`):** Exact crossover where $\{1, 4\}^m$ (`P_0 = 0`, rate $\log 2 + \eta$) overtakes $I_1^{m/2}$ is **`eta_c = 0.118581228`** (at `m = 2`: `|S*| = 5` for $\eta \le 0.115$, `|S*| = 4` for $\eta \ge 0.120$; at `m = 3`: `|S*| = 10` even at $\eta = 0.120$ gives `0.81421098 > 0.81314718` before `|S*| = 8` takes over by $\eta = 0.200$).
- **4B (Exact $Q_t$-supporting Marton dual weights $u^*(t) = \log(Q_t / d^*)$, fixed-block-$m$ tilted-dual achievable ceiling):**

| $t$ | $\lambda(C_5, Q_t)$ | $I_1 \times I_4$ on $Q_t$ | `m = 2` (`|S*|`, ceil) | `m = 3` (`|S*|`, ceil) |
| ---: | ---: | ---: | :--- | :--- |
| `0.05` | `0.804227` | `0.803919` | `5`, `0.804094` (`gap +0.000133`) | `10`, `0.772899` (`gap +0.031328`) |
| `0.10` | `0.802785` | `0.801513` | `5`, `0.802260` (`gap +0.000525`) | `10`, `0.776362` (`gap +0.026423`) |
| `0.20` | `0.797210` | `0.791819` | `5`, `0.795186` (`gap +0.002024`) | `10`, `0.778064` (`gap +0.019146`) |
| `0.40` | `0.775947` | `0.751830` | `5`, `0.768309` (`gap +0.007639`) | `10`, `0.763577` (`gap +0.012370`) |
| `0.60` | `0.740492` | `0.680043` | `4`, `0.732802` (`gap +0.007690`) | `10`, `0.733717` (`gap +0.006776`) |
| `0.80` | `0.684286` | `0.563864` | `4`, `0.682885` (`gap +0.001400`) | `8`, `0.682885` (`gap +0.001400`) |

*(Note: $\alpha_w$ is supermultiplicative, so these values are fixed-block-$m$ tilted-dual achievable ceilings, not universal upper bounds on $C(C_5, Q_t)$.)*

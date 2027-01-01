# Theorem Note — Exact $\sigma$-Invariant Law & `8/5` Curvature Gap on $C(C_5, Q_t)$ (`Move 120`)

**Status:** `proved (written)` (`Theorem 120.1`, `Theorem 120.2`), verified by [`checks/check_c5_qt.py`](checks/check_c5_qt.py).  
**Why this matters:** Attacks the simplest genuinely open zero-error capacity problem carrying the exact same Lovász-tightness wall as $\Theta(C_7)$ — the non-uniform fixed-type capacity $C(C_5, P)$ of the 5-cycle (open since Marton 1993; confirmed open in Tuncel–Nayak–Koulgi–Rose 2009 and Charpenay–Le Treust–Roumy 2023/2025). Unlike earlier `iff` restatements of $\Theta(C_7) < \vartheta(C_7)$, **Conjecture 120.3** below is a concrete, non-tautological variance inequality with an exact `8/5` constant gap proved for every shifted linear $[2k, k]_5$ code.

---

## 1. Theorem 120.1 — Exact $\sigma$-Invariant Family Law (`proved (written)`)

Let $\sigma : \mathbb{Z}_5 \to \mathbb{Z}_5$ be the self-complement isomorphism $\sigma(i) = 2i \bmod 5$. For every $a \in [0, 1]$, define the $\sigma$-invariant distribution
$$P_a := \Big(a,\; \tfrac{1-a}{4},\; \tfrac{1-a}{4},\; \tfrac{1-a}{4},\; \tfrac{1-a}{4}\Big) \in \Delta_5.$$
Then:
$$C(C_5, P_a) \;=\; \lambda(C_5, P_a) \;=\; \frac{1}{2}\, H(P_a).$$

**Proof (5 lines):**
1. *Upper bound:* By Marton's splitting theorem (Marton 1993, Thm. 2), $\lambda(C_5, P) + \lambda(C_5, \sigma_* P) = H(P)$ for every $P \in \Delta_5$. Since $\sigma_* P_a = P_a$, we have $C(C_5, P_a) \le \lambda(C_5, P_a) = \frac{1}{2} H(P_a)$.
2. *Lower bound:* Let $I_5 = \{(i, \sigma(i)) : i \in \mathbb{Z}_5\} \subset C_5^{\boxtimes 2}$ (a valid 5-IS). Drawing pairs i.i.d. from $I_5$ with distribution $P_a$ (or fixed-type compositions of length $2n$ using $n P_a(i)$ copies of $(i, \sigma(i))$) produces a valid zero-error code on $C_5^{\boxtimes 2n}$ with single-letter empirical distribution $\frac{1}{2}(P_a + \sigma_* P_a) = P_a$ and asymptotic rate $\frac{1}{2} H(P_a)$. $\blacksquare$

*(Literature note: Tuncel et al. 2009 and Charpenay–Le Treust–Roumy 2023/2025 state the only known solved case on $C_5$ is the uniform distribution $a = 1/5$. Also, for the 2-letter diagonal $I_5$, the linear system $\frac{1}{2}(p + \sigma_* p) = P$ is solvable if and only if $P_1 + P_4 = P_2 + P_3$.)*

---

## 2. Exact Expansion of Marton's $\lambda(C_5, Q_t)$ on the $\sigma$-Antisymmetric Line

Define the orthogonal complement line to $\sigma$-invariance:
$$Q_t := \frac{1}{5}(1,\; 1 + t,\; 1 - t,\; 1 - t,\; 1 + t), \qquad t \in [-1, 1].$$
Notice $\sigma_* Q_t = Q_{-t}$ and $H(Q_t) = \log 5 - \frac{2}{5} t^2 + O(t^4)$. By Marton splitting, $\lambda(C_5, Q_t) + \lambda(C_5, Q_{-t}) = H(Q_t)$, so the **even part** of $\lambda(C_5, Q_t)$ is identically $\frac{1}{2} H(Q_t)$:
$$\lambda(C_5, Q_t) \;=\; \frac{1}{2}\log 5 \;-\; \mathbf{\frac{1}{5}}\, t^2 \;+\; c_3\, t^3 \;+\; O(t^4), \qquad c_3 \approx +0.06949,$$
with endpoints $\lambda(Q_{+1}) = \frac{4}{5}\log 2$ and $\lambda(Q_{-1}) = h_2(1/5)$. *(Verified to `< 1e-6` in `checks/check_c5_qt.py`.)*

---

## 3. Smooth $O(t^2)$ Tilting of Shifted $I_5$ vs. Linear $O(|t|)$ Time-Sharing

Define $\phi_1 : \mathbb{Z}_5 \to \{-1, 0, +1\}$ by $\phi_1(0) = 0$, $\phi_1(1) = \phi_1(4) = +1$, $\phi_1(2) = \phi_1(3) = -1$, and $\phi(x) := \sum_{j=1}^m \phi_1(x_j)$ on $\mathbb{Z}_5^m$. Note that on $Q_t$, $\mathbb{E}_{Q_t}[\phi_1] = \frac{4}{5} t$.

For **any** independent set $S \subset C_5^{\boxtimes m}$ with uniform empirical marginal $U = (\frac{1}{5})^5$, exponentially tilting codeword probabilities $w_x \propto e^{\eta \phi(x)}$ matches $\mathbb{E}[\phi]/m = \frac{4}{5} t$ with **zero first derivative ($C'(0) = 0$)** and exact second-order curvature:
$$R_{\mathrm{tilt}}(S;\, Q_t) \;=\; \frac{\log |S|}{m} \;-\; c_{\mathrm{code}}(S)\, t^2 \;+\; O(t^3), \qquad c_{\mathrm{code}}(S) \;=\; \frac{m}{2\operatorname{Var}_{x \sim \mathrm{Unif}(S)}(\phi(x))} \cdot \left(\frac{4}{5}\right)^2.$$

- On unshifted $I_5 = \{(b, 2b)\}$: $\phi \equiv 0$, $\operatorname{Var}(\phi) = 0$ (infeasible for any $t \neq 0$).
- On shifted $I_1 := I_5 + (0, 1) = \{(b, 2b+1)\}$ and $I_4 := I_5 + (0, 4) = \{(b, 2b+4)\}$: $\phi \in \{-2, -1, 0, +1, +2\}$, $\operatorname{Var}(\phi) = 2.0$ (`Var/m = 1.0`, **strictly beating i.i.d. uniform's `0.8`!**).
- Their product **$I_1 \times I_4 \subset C_5^{\boxtimes 4}$** (`25` words, reflection-balanced) is **feasible for $Q_t$** near $t = 0$, achieves exact curvature **$c_{\mathrm{code}} = \frac{8}{25} = 0.320000$**, and **strictly beats linear $O(|t|)$ time-sharing** for all small $t \neq 0$ (`t = 0.01`: `0.80468696` vs `ts = 0.80221694`, `lam = 0.80469903`).

---

## 4. Theorem 120.2 — Exact Parallel-Column Exclusion & `8/5` Curvature Gap for All Linear $[2k, k]_5$ Codes (`proved (written)`)

> **Theorem 120.2.** For every integer $k \ge 1$, every linear $[2k, k]_5$ independent set $S \subseteq C_5^{\boxtimes 2k}$ of size $5^k$, and every shift $s \in \mathbb{F}_5^{2k}$:
> 1. No two columns $c_i, c_j$ of a generator matrix $G \in \mathbb{F}_5^{k \times 2k}$ satisfy $c_j = \pm c_i$ (and no column is zero).
> 2. Every 1D projective line $L$ in the column multiset of $G$ has size $|L| \le 2$; if $|L| = 2$, its multipliers are $(1, \pm 2)$.
> 3. $\operatorname{Var}_{x \sim \mathrm{Unif}(S + s)}(\phi(x)) \le 2k = m$.
> 4. Every shifted linear $[2k, k]_5$ code incurs a universal **`8/5 = 1.6×` curvature gap** below Marton's $\lambda(C_5, Q_t)$:
>    $$c_{\mathrm{code}}(S + s) \;\ge\; \frac{8}{25} \;=\; 0.320000 \;>\; 0.200000 \;=\; \frac{1}{5} \;=\; c_\lambda(C_5, Q_t).$$

**Proof (self-contained, all $k \ge 1$):**
1. No column $c_i$ is zero, else deleting coordinate $i$ produces an independent set of size $5^k$ in $C_5^{\boxtimes (2k-1)}$, contradicting $\alpha(C_5^{\boxtimes (2k-1)}) \le \vartheta(C_5)^{2k-1} = 5^{k-1/2}$.
2. Suppose for contradiction that $c_j = \pm c_i$ for distinct $i, j$. Change basis of $\mathbb{F}_5^k$ so $c_i = e_1$ and $c_j = \pm e_1$. Consider the slice $T := \{x_{\setminus\{i,j\}} : x \in S,\; x_i = 0\} \subseteq C_5^{\boxtimes(2k-2)}$. Since $u_1 = 0 \implies x_i = x_j = 0$, distinct words of $T$ must separate outside $\{i, j\}$, so $T$ is a valid independent set of size **$5^{k-1}$** in $C_5^{\boxtimes(2k-2)}$. Now take $u_1 = 1$: every resulting codeword has the form $(1, \pm 1, b + t)$ for $t \in T$, where $b \in \mathbb{F}_5^{2k-2}$ is the restriction of row 1 of $G$. Since $(0, 0, 0) \in S$ and $(1, \pm 1) \in \{0, \pm 1\}^2$, every $b + t$ must be non-adjacent to $0$ in $C_5^{\boxtimes(2k-2)}$. Equivalently, $-b \notin T$ is non-adjacent to every $t \in T$, so $T \cup \{-b\}$ is an independent set of size **$5^{k-1} + 1$** in $C_5^{\boxtimes(2k-2)}$ — contradicting $\alpha(C_5^{\boxtimes(2k-2)}) \le \vartheta(C_5)^{2k-2} = 5^{k-1}$.
3. On $\mathbb{F}_5^\times = \{\pm 1, \pm 2\}$, any 3 nonzero scalars contain two with ratio $\pm 1$; hence every 1D projective line $L$ has $|L| \le 2$, and if $|L| = 2$ its multipliers are $(1, \pm 2)$ (up to nonzero scaling).
4. Distinct 1D projective lines are pairwise linearly independent, so their shifted $\phi_1$-sums are pairwise independent (hence uncorrelated) and have mean $0$:
   $$\operatorname{Var}(\phi) = \sum_{L} \operatorname{Var}\!\Big(\sum_{c \in L} \phi_1(c u + s_c)\Big).$$
   By exact enumeration (`checks/check_c5_qt.py`), $\max_s V(1) = 0.8 \le 1$, and $\max_s V(1, 2) = \max_s V(1, -2) = 2.0 = 2 \cdot 1$ (whereas the forbidden $(1, 1)$ pair would have achieved $V(1, 1) = 3.2$, matching $c_\lambda = 1/5$!). Summing over all $L$ yields $\operatorname{Var}(\phi) \le \sum_L |L| = 2k = m$.
5. Substituting $\operatorname{Var}(\phi) \le m$ into $c_{\mathrm{code}} = \frac{m}{2\operatorname{Var}(\phi)}(\frac{4}{5})^2$ yields $c_{\mathrm{code}} \ge \frac{8}{25} = 0.32 > 0.20 = c_\lambda$. $\blacksquare$

*(Empirical check: all `10` max `5`-ISs of $C_5^2$ and all `88 × 625` shifted linear $[4, 2]_5$ ISs satisfy $\operatorname{Var}(\phi)/m \le 1.000000$ with equality on `I_1 × I_4`; weighted $C_5[10, 11, 9, 9, 11]$ gives best shifted $I_5 = 501$ vs $\vartheta_w^2 = 509.7073$.)*

---

## 5. Conjecture 120.3 — Universal Variance Cap & First Strict Gap $C(C_5, Q_t) < \lambda(C_5, Q_t)$ (`conjecture`)

> **Conjecture 120.3 (Non-tautological, independent of `C_7`):**
> There exists $\varepsilon > 0$ such that for every integer $k \ge 1$ and every (possibly **nonlinear**) independent set $S \subseteq C_5^{\boxtimes 2k}$ of size $5^k$,
> $$\operatorname{Var}_{x \sim \mathrm{Unif}(S)}(\phi(x)) \;\le\; \Big(\frac{8}{5} - \varepsilon\Big)\cdot 2k \qquad (\text{candidate sharp constant: } 1 \cdot 2k,\text{ attained by } I_1^{\times k}).$$

- **Why this matters (both directions):**
  - **Refuting it** (exhibiting a nonlinear $S \subseteq C_5^{\boxtimes 2k}$ of size $5^k$ with $\operatorname{Var}(\phi)/2k > 1$, approaching $8/5$) gives a **genuinely new nonlinear coding engine on $C_5$** that provably beats *every* linear $[2k, k]_5$ code on $Q_t$ and can be tested directly on `P* = C_5[359, 19, 8, 8, 348]` toward $\Theta(C_7) \ge 3.2589102$.
  - **Proving it** (even extending Theorem 120.2's 5-line parallel-pair exclusion to nonlinear $5^k$-ISs and ruling out sub-rate $O(t^2)$-loss parallel-pair codes) is a concrete step toward the **first-ever strict gap $C(C_5, Q_t) < \lambda(C_5, Q_t)$ below Marton/Lovász theta on the 5-cycle** — breaking the 33-year-old Marton (1993) open problem.

*(Note: A single tilted `I_5` satisfies $\max_w H(w)/m$ matching `Q_t` only for `t = 0` at `I_5`; proving `C(C_5, Q_t) < lambda(C_5, Q_t)` unconditionally also requires ruling out sub-optimal codes of size $5^{m/2} e^{-c_0 t^2 m}$ achieving larger $\operatorname{Var}(\phi)/m$ — the immediate next pen-and-paper lemma for Move 121.)*

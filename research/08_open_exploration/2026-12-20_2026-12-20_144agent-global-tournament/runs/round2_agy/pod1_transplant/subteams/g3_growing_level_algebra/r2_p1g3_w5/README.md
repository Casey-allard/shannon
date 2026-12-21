# r2_p1g3_w5 — Asymptotic Conditioning-Decay Barrier for `k(d) = o(d)` (Sharpening Bucket 27)

- **Pod / Subteam:** `pod1_transplant` / `g3_growing_level_algebra`
- **Role:** `r2_p1g3_w5`
- **Status:** `proved (written proof)` (Theorems 1–2 and the pure-conditioning barrier); `numerical` (`CLARABEL`-verified SDPs for Theorems 1 and 3, asymptotic tables in `output.json`).
- **Candidate:** `false` (this is an obstruction/barrier sharpening of Bucket 27, not a new spectral upper bound on $\Theta(C_7)$).

## Summary Answer

**Yes — $k(d) = \Omega((7/3)^d)$ (with sharp leading constant $c = 1$) is rigorously forced for pure vertex conditioning to beat the vertex-transitive deletion floor at *any* constant per-dimension rate $\vartheta(C_7) - \varepsilon < \vartheta(C_7)$.**

Specifically, let $\vartheta := \vartheta(C_7) = \frac{7\cos(\pi/7)}{1+\cos(\pi/7)} = 3.3176672073940954$, $r := 3/7$, and $R := 7/3 = 2.3333333333333335$.

- **Exact unshifted deletion floor:** $F_{\mathrm{del}}(d, k) := \vartheta^d(1 - (k-1)(3/7)^d)$ satisfies
  $$F_{\mathrm{del}}(d, k)^{1/d} \le \vartheta - \varepsilon \iff k \ge k_{\mathrm{del}}^*(d, \varepsilon) := 1 + \left(1 - \left(1 - \frac{\varepsilon}{\vartheta}\right)^d\right)\left(\frac{7}{3}\right)^d = (1 - o(1))\left(\frac{7}{3}\right)^d.$$
- **Exact shifted conditioning floor:** $F_{\mathrm{cond}}(d, k) := (k - 1) + \vartheta^d\max(0, 1 - (k-1)(3/7)^d)$ is strictly tighter (because $3\vartheta/7 = 1.4218573745974694 > 1$) and for any $\varepsilon \in (0, \vartheta - 7/3)$ requires
  $$k \ge k_{\mathrm{cond}}^*(d, \varepsilon) := 1 + \frac{1 - (1 - \varepsilon/\vartheta)^d}{(3/7)^d - \vartheta^{-d}} = (1 + o(1))\left(\frac{7}{3}\right)^d,$$
  with minimum floor value $(7/3)^d$ attained at $k = 1 + (7/3)^d < \Theta_{\mathrm{LB}}(C_7)^d \approx 3.258840^d$.
- **For $k(d) = o(d)$ (and in fact any $k(d) = o((7/3)^d)$, including $\mathrm{poly}(d)$, $2^d$, and $2.3^d$):** $\lim_{d\to\infty} F_{\mathrm{del}}(d, k(d))^{1/d} = \vartheta(C_7)$, with per-dimension gap decaying as $(1+o(1))\vartheta \frac{k(d)-1}{d}(3/7)^d$ (so $o((3/7)^d)$ for $k(d) = o(d)$).
- **Random conditioning set overlap:** For a uniformly random $(k-1)$-subset $S \subseteq \mathbb{Z}_7^d$, $\mathbb{E}[|V \setminus N[S]|/7^d] = (1 - (3/7)^d)^{k-1}$, requiring $k(d) \ge (1+o(1))\ln(\vartheta/(\vartheta-\varepsilon)) \cdot d(7/3)^d = \Omega(d(7/3)^d)$ to drop below $(\vartheta - \varepsilon)^d$.
- **Critical Bucket 27 sharpening (scope boundary):** The deletion floor transfers unconditionally to *pure (uncoupled)* vertex conditioning $\vartheta_k^{\mathrm{cond,min}}(G) := \min_{S \in \mathcal{I}(G),\,|S|=k-1}(|S| + \vartheta(G - N[S]))$, **but** the shifted floor $1 + (1 - m/n)\vartheta(G)$ does **not** hold universally for the *coupled* $S_3$-symmetric Terwilliger SDP $\vartheta_3(G)$: we give 5 explicit `CLARABEL`-verified circulant counterexamples (e.g., `Circ(13; {1, 5})` gap `-0.029206`, `Circ(25; {1, 7})` gap `-0.569139`).

---

## Theorem 1 — Exact Vertex-Transitive Deletion Floor and Two-Sided Sandwich (`proved (written proof)`)

Let $G = (V, E)$ be a vertex-transitive graph with $n = |V|$ and closed-neighborhood size $m = |N[v]|$. For every subset $S \subseteq V$ of size $|S| = k - 1$:

1. **Lower bound ($\mathrm{TH}$-restriction):**
   $$\vartheta(G - N[S]) \ge \left(1 - \frac{|N[S]|}{n}\right)\vartheta(G) \ge \max\!\left(0,\; 1 - (k-1)\frac{m}{n}\right)\vartheta(G).$$
   *Proof.* Consider the theta-body SDP $\mathrm{TH}(G) = \{x \in \mathbb{R}_+^V : \exists X \succeq 0\text{ on }\{0\}\cup V,\; X_{00}=1,\; X_{0v}=X_{vv}=x_v,\; X_{uv}=0\text{ for }uv\in E\}$. Take an optimal $X$ with $\sum_{v\in V} x_v = \vartheta(G)$ and average over the finite group $\operatorname{Aut}(G)$. Convexity preserves PSDness, nonnegativity, $X_{00}=1$, and edge zeros, yielding $\bar{X}$ with $\bar{X}_{0v}=\bar{X}_{vv}=\vartheta(G)/n$ for every $v\in V$. For any $U \subseteq V$, the principal submatrix $\bar{X}_{\{0\}\cup U,\{0\}\cup U}$ certifies $\frac{\vartheta(G)}{n}\mathbf{1}_U \in \mathrm{TH}(G[U])$, so $\vartheta(G[U]) \ge \frac{|U|}{n}\vartheta(G)$. Taking $U = V \setminus N[S]$ and applying the union bound $|N[S]| = |\bigcup_{v\in S} N[v]| \le (k-1)m$ (plus trivial $\vartheta \ge 0$) gives the bound. Notice neighborhood overlap strictly *reduces* $|N[S]|$ and thus strictly *raises* the floor. $\square$

2. **Upper bound (handle projection, for $S \in \mathcal{I}(G)$):**
   $$\vartheta(G - N[S]) \le \vartheta(G) - |S|.$$
   *Proof.* Take an $\operatorname{Aut}(G)$-averaged optimal orthonormal representation $\{u_v : v\in V\}$ of $\overline{G}$ with unit handle $c$ such that $(c^T u_v)^2 = 1/\vartheta(G)$ for all $v\in V$. Because $S \in \mathcal{I}(G)$ is a clique in $\overline{G}$, $\{u_v : v\in S\}$ is orthonormal, and every $w \in V \setminus N[S]$ satisfies $u_w \perp \operatorname{span}\{u_v : v\in S\}$. Projecting $c$ onto $\operatorname{span}\{u_v : v\in S\}^\perp$ gives $c'$ with $\|c'\|^2 = 1 - |S|/\vartheta(G)$ and $(c'^T u_w)^2 = 1/\vartheta(G)$. If $\|c'\| > 0$, normalizing $\hat{c} = c'/\|c'\|$ gives $\vartheta(G - N[S]) \le \|c'\|^2 \vartheta(G) = \vartheta(G) - |S|$ (if $\|c'\| = 0$, then $|S| = \vartheta(G) = \alpha(G)$ and $V = N[S]$). $\square$

3. **Combined exact sandwich (every $S \in \mathcal{I}(G)$, $|S| = k - 1$):**
   $$(k - 1) + \vartheta(G)\max\!\left(0,\; 1 - (k-1)\frac{m}{n}\right) \le |S| + \vartheta(G - N[S]) \le \vartheta(G).$$
   Greedy independent-set selection gives $\vartheta(G) \ge \alpha(G) \ge n/m$, so $\frac{m}{n} \ge \frac{1}{\vartheta(G)}$ always (strictly on $C_7^{\boxtimes d}$, where $3\vartheta(C_7)/7 = 1.4218573745974694 > 1$).

*(Remark: The naive primal matrix restriction $\tilde{B} = \frac{1}{1-|W|/n}B_{U,U}$ yields only $(1 - \frac{|W|}{n-|W|})\vartheta(G)$, strictly weaker than the $\mathrm{TH}$-restriction bound $(1 - \frac{|W|}{n})\vartheta(G)$.)*

---

## Theorem 2 — Exact Growth Rate $k(d)$ Required to Beat the Deletion Floor (`proved (written proof)`)

Set $G = C_7^{\boxtimes d}$, so $n = 7^d$, $m = 3^d$, $r = 3/7$, $R = 7/3$, and $\vartheta = \vartheta(C_7) = 3.3176672073940954$.

1. **Exact algebraic inversion ($F_{\mathrm{del}}(d, k) = \vartheta^d(1 - (k-1)r^d)$):**
   For any $\eta_d \in (0, 1)$,
   $$F_{\mathrm{del}}(d, k)^{1/d} \le \vartheta(1 - \eta_d) \iff 1 - (k-1)r^d \le (1 - \eta_d)^d \iff k \ge 1 + \big(1 - (1 - \eta_d)^d\big)R^d.$$
   Complete regime classification as $d \to \infty$:
   - **(i) Constant gap $\eta_d = \varepsilon/\vartheta > 0$ (or any $d\eta_d \to \infty$):** $(1 - \eta_d)^d \le e^{-d\eta_d} \to 0$, so
     $$k(d) \ge 1 + (1 - o(1))\left(\frac{7}{3}\right)^d \implies \liminf_{d\to\infty} \frac{k(d)}{(7/3)^d} \ge 1.$$
     Thus $k(d) = \Omega((7/3)^d)$ with **exact sharp constant $1$** is necessary and sufficient.
   - **(ii) Constant-factor drop $d\eta_d \to c \in (0, \infty)$ ($F_{\mathrm{del}}/\vartheta^d \le e^{-c}$):** $k(d) \ge 1 + (1 - e^{-c} + o(1))(7/3)^d = \Omega((7/3)^d)$.
   - **(iii) Vanishing gap $d\eta_d \to 0^+$ ($F_{\mathrm{del}}/\vartheta^d \to 1$):** $k(d) \ge 1 + (1 - o(1))\,d\eta_d (7/3)^d$.
   - **(iv) Sub-threshold $k(d) = o((7/3)^d)$** (covering $k(d) = o(d)$, $\mathrm{poly}(d)$, $2^d$, and $(7/3 - \delta)^d$):
     $$\frac{F_{\mathrm{del}}(d, k(d))}{\vartheta^d} = 1 - o(1) \to 1, \qquad \vartheta - F_{\mathrm{del}}(d, k(d))^{1/d} = (1 + o(1))\,\vartheta\,\frac{k(d)-1}{d}\left(\frac{3}{7}\right)^d \to 0.$$
     In particular, for $k(d) = o(d)$ the per-dimension gap is $o((3/7)^d)$. $\square$

2. **Exact algebraic inversion ($F_{\mathrm{cond}}(d, k) = (k-1) + \vartheta^d\max(0, 1 - (k-1)r^d)$):**
   Because $r = 3/7 > 1/\vartheta = 0.3014166032$, $F_{\mathrm{cond}}(d, k)$ decreases linearly on $[1, 1 + R^d]$ from $\vartheta^d$ to its unique global minimum $R^d = (7/3)^d$, then increases linearly as $k - 1$. For any $\rho = \vartheta - \varepsilon \in (7/3, \vartheta)$,
   $$F_{\mathrm{cond}}(d, k) \le \rho^d \iff k \in \left[k_{\mathrm{cond}}^*(d, \varepsilon),\; 1 + \rho^d\right], \quad k_{\mathrm{cond}}^*(d, \varepsilon) := 1 + \frac{1 - (1 - \varepsilon/\vartheta)^d}{(3/7)^d - \vartheta^{-d}} = \frac{1 + o(1)}{1 - (7/(3\vartheta))^d}\left(\frac{7}{3}\right)^d.$$
   Since $7/(3\vartheta) = 0.7033054213915808 < 1$, we have $k_{\mathrm{cond}}^*(d, \varepsilon) > k_{\mathrm{del}}^*(d, \varepsilon)$ strictly for all $d \ge 1$ and $\lim_{d\to\infty} k_{\mathrm{cond}}^*(d, \varepsilon)/(7/3)^d = 1$. Moreover, since $7/3 < 3.258840066218353 = \Theta_{\mathrm{LB}}(C_7)$, independent sets of size $k = \Theta((7/3)^d)$ do exist for large $d$. $\square$

3. **Random conditioning set (overlap correction):**
   If $S \subseteq \mathbb{Z}_7^d$ is drawn uniformly with $|S| = k - 1$ (with replacement), each vertex lies outside $N[S]$ with probability $(1 - r^d)^{k-1}$. Setting $\mathbb{E}[|V\setminus N[S]|/7^d] \le (1 - \varepsilon/\vartheta)^d$ gives
   $$k_{\mathrm{rand}}^*(d, \varepsilon) = 1 + \frac{d\ln(1 - \varepsilon/\vartheta)}{\ln(1 - (3/7)^d)} = (1 + o(1))\ln\!\left(\frac{\vartheta}{\vartheta - \varepsilon}\right)\cdot d\left(\frac{7}{3}\right)^d = \Omega\!\left(d\left(\frac{7}{3}\right)^d\right).$$
   For $\rho = 3.30$, $\ln(\vartheta/3.30) = 0.005339$; for $\rho = \Theta_{\mathrm{LB}}(C_7) = 3.258840066218353$, $\ln(\vartheta/\Theta_{\mathrm{LB}}) = 0.017891$.

---

## Theorem 3 — Exact Bucket 27 Scope Boundary: Pure Conditioning vs. Coupled `S_3`-Symmetric Terwilliger $\vartheta_3$ (`numerical` + `proved` separation)

Bucket 27 (`MASTER_OBSTRUCTION_MAP_2026-12-20.md` §2 line 46, §6 E1) passes from the true single-set deletion floor $\vartheta(\overline{N}(0)) \ge (1 - (3/7)^d)\vartheta(C_7)^d$ (confirmed: `8.985237`, `33.642745`, `117.065010` at $d=2,3,4$) directly to $\vartheta_k(C_7^{\boxtimes d})/\vartheta(C_7)^d \ge 1 - O(k(3/7)^d)$.

- **What is rigorously closed:** Pure uncoupled vertex conditioning $\vartheta_k^{\mathrm{cond,min}}(C_7^{\boxtimes d}) = \min_{S\in\mathcal{I},|S|=k-1}(|S| + \vartheta(C_7^{\boxtimes d} - N[S]))$ obeys Theorems 1–2 unconditionally, forcing $k(d) = \Omega((7/3)^d)$.
- **What is NOT automatic from the single-set deletion lemma:** For the *coupled* $S_3$-symmetric 3-point Terwilliger SDP $\vartheta_3(G)$ (global $M_1 \succeq 0$ + $S_3$-symmetric $M_0 \succeq 0$), the shifted floor $F_{\mathrm{cond}} = 1 + (1 - m/n)\vartheta(G)$ **fails** on explicit vertex-transitive circulant graphs (`CLARABEL`-certified in `script.py` / `output.json`):

| Graph | $n$ | $m$ | $\alpha$ | $\vartheta(G)$ | $1 + \vartheta(G - N[0])$ | $\vartheta_3^{S_3}(G)$ | $F_{\mathrm{cond}}$ | $\vartheta_3^{S_3} - F_{\mathrm{cond}}$ | $\vartheta_3^{S_3} - F_{\mathrm{del}}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `Circ(13; {1, 5})` | 13 | 5 | 4 | 5.181737 | 4.467844 | 4.159555 | 4.188761 | **-0.029206** | +0.970794 |
| `Circ(17; {1, 5})` | 17 | 5 | 6 | 7.203934 | 6.426423 | 6.046034 | 6.085130 | **-0.039096** | +0.960904 |
| `Circ(19; {1, 7})` | 19 | 5 | 7 | 8.184285 | 7.374411 | 7.005019 | 7.030526 | **-0.025507** | +0.974493 |
| `Circ(23; {1, 7})` | 23 | 5 | 8 | 9.957945 | 9.061047 | 8.332026 | 8.793174 | **-0.461148** | +0.538852 |
| `Circ(25; {1, 7})` | 25 | 5 | 9 | 11.224145 | 10.257952 | 9.410177 | 9.979316 | **-0.569139** | +0.430861 |

Adding nonnegativity `M0 >= 0` leaves all five violations unchanged to $10^{-6}$, and adding extra localizers (e.g., $M^{(\neg 0)} \succeq 0$) can only decrease $\vartheta_3$ further, making the counterexamples strictly stronger. On all 9/9 tested circulants, the *unshifted* floor $F_{\mathrm{del}} = (1 - m/n)\vartheta(G)$ was **not** violated by $\vartheta_3^{S_3}(G)$ (smallest margin: `+0.430861` on `Circ(25; {1, 7})`).

**Solver receipt summary (`CLARABEL`, Python 3.15, `-W error`):** across all 9 `theta3_S3` solves, `status = "optimal"`, `min_dual_eig >= 1.19e-09`, `max_eq_residual <= 4.45e-13`, and worst raw PSD complementarity `<P, D>` was `6.17e-07` (`Circ(25; {1, 7})`), with `1.25e-08` on `Circ(13; {1, 5})`.

---

## Numerical Verification Summary (from `output.json`)

- **Constants:** $\vartheta(C_7) = 3.317667207394095392733208298072$ (cubic residual in $\rho = 2\cos(\pi/7)$: `2.000e-59`), $3\vartheta(C_7)/7 = 1.4218573745974694$, $7/(3\vartheta(C_7)) = 0.7033054213915808$.
- **§6 E1 & E3 checks:** $F_{\mathrm{del}}(d, 2) = 8.985237, 33.642745, 117.065010$ at $d = 2, 3, 4$ (exact match); $\lfloor\vartheta(C_7)^d\rfloor = [3, 11, 36, 121, 401, 1333, 4424]$ for $d = 1..7$ (exact match).
- **Theorem 1 exact sandwiches on $C_7^{\boxtimes 1}, C_7^{\boxtimes 2}$ (8/8 cases exact):**
  - $d = 2, |S| = 1$: $\vartheta(C_7^2 - N[0]) = 9.747682$, $1 + \vartheta = 10.747682$ (vs. union floor `8.985237`, shifted floor `9.985237`, handle upper bound `10.006916`).
  - $d = 2, |S| = 2$ disjoint (`|N[S]|=18`): $\vartheta = 8.060496$ (vs. `6.963559`); overlap (`|N[S]|=15`): $\vartheta = 8.367918$ (vs. exact floor `7.637452`).
  - $d = 2, |S| = 3$ disjoint (`|N[S]|=27`): $\vartheta = 6.633612$, $3 + \vartheta = 9.633612 < 10 = \alpha(C_7^2)$.
  - $d = 2, |S| = 4$ disjoint (`|N[S]|=36`): $\vartheta = 5.633612$, $4 + \vartheta = 9.633612 < 10 = \alpha(C_7^2)$.
  - $\mathrm{TH}$-restriction primal matrix $\bar{X}_{\{0\}\cup U,\{0\}\cup U}$: `min_eig >= -9.83e-10` across all 8 cases.
- **Crossover convergence ($d = 100$):**
  - $\rho = 3.30$: $k_{\mathrm{del}}^*/(7/3)^d = 0.413711$, $k_{\mathrm{cond}}^*/(7/3)^d = 0.413711$ ($\to 1$ as $d\to\infty$).
  - $\rho = \Theta_{\mathrm{LB}}(C_7) = 3.258840$: $k_{\mathrm{del}}^*/(7/3)^d = 0.832882$, $k_{\mathrm{cond}}^*/(7/3)^d = 0.832882$ ($\to 1$ as $d\to\infty$).
- **Sub-threshold schedules ($d = 80$):**
  - $k(d) = \lfloor\sqrt{d}\rfloor+1$: gap `1.210e-30` (`rate = 3.3176672074`).
  - $k(d) = d$: gap `1.195e-29`.
  - $k(d) = 2^d$: gap `1.828e-07` (`rate = 3.3176670246`).
  - $k(d) = \lfloor 2.3^d\rfloor$: gap `1.573e-02` (`rate = 3.3019365788`).
  - $k(d) = \lfloor 0.5\cdot(7/3)^d\rfloor$: $F_{\mathrm{del}}/\vartheta^d = 0.500000$, yet `rate = 3.2890459826` (`gap = 2.862e-02 -> 0`).

## Separation of Claims

- **Proved (written proof):** Theorems 1 and 2 in full generality (all $d \ge 1$, all vertex-transitive $G$, all subsets $S$ of size $k-1$, complete regime classification of $k(d)$ for $F_{\mathrm{del}}$, $F_{\mathrm{cond}}$, and random-$S$ overlap).
- **Numerical (`CLARABEL` SDP, Python 3.15, `-W error`):** Verification of Theorem 1 sandwiches on $C_7, C_7^{\boxtimes 2}$; §6 E1/E3 checks; asymptotic tables up to $d=100$; Theorem 3 counterexamples (`5/9` circulants violating $F_{\mathrm{cond}}$ under coupled $\vartheta_3^{S_3}$).
- **Open (explicitly NOT claimed refuted or proved):** Whether the *unshifted* floor $(1 - (k-1)m/n)\vartheta(G)$ holds universally for globally coupled $S_{k+1}$-symmetric Lasserre/Terwilliger hierarchies $\mathrm{Las}_k(G)$ / $\vartheta_k(G)$ without an extra global PSD lift lemma.

## Reproduction

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod1_transplant/subteams/g3_growing_level_algebra/r2_p1g3_w5/script.py
```

## Files Written

- `script.py` — reproducible exact-`Decimal` + `CLARABEL` SDP verification script.
- `output.json` — structured results and `CLARABEL` solver receipts.
- `README.md` — rigorous written proofs of Theorems 1–2 and Theorem 3 scope-boundary report.
- `submission.json` — Round-2 tournament submission record.

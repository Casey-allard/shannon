# Team `Alpha-Kill-q3-Asymptotic` — Chunk 7 Report

**Directory:** `research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk7/alpha_kill_q3/`  
**Deliverables:**
- [`script.py`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk7/alpha_kill_q3/script.py) — clean, self-contained, `-B -W error` zero-warning execution (`8.493 s`, exit `0`)
- [`results.json`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk7/alpha_kill_q3/results.json)
- `REPORT.md`

---

## Executive Summary

**Bottom line:** As a raw $k$-point pseudo-moment ($m \le k$) with $\mu_1 = \beta_k \vartheta^d$ and $\beta_k = c^{-(k-2)}$ (`0.591009` for `q_3`, `0.349292` for `q_4` on $C_7$), `Alpha-D5`'s $q_k$ **provably survives every $O(1)$-vertex set-level inequality** for all $d \ge d_0(|S|)$ — and numerically survives `L(1-y_0)`, `M_2` (for `q_4`), conditional Stieltjes, Hausdorff on $[0, \vartheta^d]$, 3-body Shearer/SSA, and Fourier `Qhat[0, ξ]/phat[ξ]` as $d \to \infty$. We **prove three exact, zero-decay ($\Omega(1)$) killers** separating `q_k` from genuine $\vartheta^d$-optimal independent-set distributions (all passing `C5_4_kf`, `C7_d3_M33`, `C7_d4_M108`, `C7_d5_M367`, and `C7_d4_rand_greedy_M82`):

| Test / Theorem | Target | Scaling / Value | Verdict |
|---|---|---|---|
| **1. Local Realizability Theorem** (all $2^s$ Boolean events, $\alpha(G[S])$, Shearer, SSA) | Raw $q_3, q_4, s_d$ | $\lvert p_A(S)/q_a(A) - 1\rvert \le (1 + \beta\alpha_1^d c^{s-1})^s - 1 \to 0$ | **`PROVED`** (NO $O(1)$-vertex cut can kill $q_k$ asymptotically!) |
| **2. Cardinality moments & Hankel/Pearson $H_2$** | Raw $q_3, q_4, q_5$ | $C_5$ `q_3`: `kurt - skew^2 - 1` = **`-0.02779`** ($d=3$), **`-0.09544`** ($d=4$), then $\to +2.000$ ($d \ge 5$). $C_7$: positive for all $d \ge 1$. | **`EXACT_NUMERICAL`** (finite-$d$ only; Gaussian limit) |
| **3. Physical positivity, `L(1-y_0)`, `M_2`, `Qhat[0,ξ]`** | Raw $q_3, q_4$ | `L(1-y_0)` strictly PD and **increasing** with $d$ (`C_7`: `+0.1676 -> +0.1933`). `M_2` PD for `q_4` ($C_5^{1,2}, C_7^{1,2}$). `Qhat[0,ξ]/phat[ξ] = μ_1 + O(1)`. | **`EXACT_NUMERICAL`** (`q_3, q_4` survive) |
| **4A. Model B killer** (conditioned on $I \neq \emptyset$, $\mu_1 = \vartheta^d$) | $q_m' = q_m / \beta_k$ ($m \ge 1$) | $\operatorname{Var}_\nu(\lvert I\rvert)/\mu_1^2 = -(1-\beta_k)(1-\vartheta^{-d}) \to -(1-\beta_k)$ (**`-0.4090`** $q_3$, **`-0.6507`** $q_4$ on $C_7$) | **`PROVED`** (all $d \ge 1$, zero decay!) |
| **4B. Model C killer** (undamped $\beta = 1$) | `s_d` | Chunk 6 bispectrum CS on $B_0$ ($\sim 1.1483^d$ vs `0`) + `M_2` (`-0.0815` $C_5^1$, `-0.1382` $C_7^1$, `-0.1463` $C_7^2$) | **`PROVED`** (all $d \ge 1$, zero decay!) |
| **4C. $G_{N[0]}$ Tensor-Embedding Theorem** ($m = k+1$ extension) | `q_3_ext` ($m=4$), `q_4_ext` ($m=5$) | Exact $\alpha_1 \lambda_{\max}(G_{N[0]}) = 1$ proves $\beta_k^*(C_n^{\boxtimes d}) \le \beta_k^*(C_n^{\boxtimes d_0})$ for all $d \ge d_0$. `q_3_ext` fails `L(x_0 x_u)` on **$C_5^{d\ge 2}$ (`-0.2380`)** and **$C_7^{d\ge 3}$ (`-0.0120`)**; `q_4_ext` fails `L(x_0 x_u x_v)` on **$C_5^{d\ge 3}$ (`-0.0619`)**. | **`PROVED`** (all $d \ge d_0$, zero decay!) |

---

## 1. Local Realizability Theorem — Why All $O(1)$-Vertex Inequalities Fail (`PROVED`)

Recall `Alpha-D5`'s pseudo-moment on $C_n^{\boxtimes d}$ ($n \in \{5, 7\}$, $\tilde s_u = s_d(u)/\alpha_1^d = 1 - g_d(u) \in [0, c]$ for $u \neq 0$, $g_d(u) = \prod_{j=1}^d g_1(u_j)$):
$$q_m(S) := (\beta \alpha_1^d)^m \prod_{\{a,b\}\subset S} \tilde s_{a-b}, \qquad \beta_k = c^{-(k-2)}.$$
**Theorem 1 (Universal Local Realizability):** Fix any integer $s \ge 1$ and any $\beta \in (0, 1]$. For every $s$-vertex induced subgraph $S \subset C_n^{\boxtimes d}$, define $p_A(S) := \sum_{C \subseteq S\setminus A} (-1)^{|C|} q_{|A|+|C|}(A\cup C)$. Then:
1. If $A$ contains an edge, every $q_{|A|+|C|}(A\cup C) = 0$, so $p_A(S) = 0$ identically.
2. If $A$ is independent with $|A| = a$, since $a + \frac{j-1}{2} \le s - 1$ for $1 \le j \le s - a$,
   $$\left|\frac{p_A(S)}{q_a(A)} - 1\right| \le \sum_{j=1}^{s-a} \binom{s-a}{j}\big(\beta \alpha_1^d c^{s-1}\big)^j = \big(1 + \beta\alpha_1^d c^{s-1}\big)^{s-a} - 1 \le \big(1 + \beta\alpha_1^d c^{s-1}\big)^s - 1.$$
Hence whenever $\beta \alpha_1^d c^{s-1} < 2^{1/s} - 1$, $p_A(S) > 0$ for **every** independent set $A \subseteq S$ (and $0$ otherwise), yielding a strictly valid joint probability distribution matching $q_m(T)$ for all $T \subseteq S$. $\square$

| Graph | Family | $d_0(s=3)$ | $d_0(4)$ | $d_0(5)$ | $d_0(6)$ | $d_0(8)$ | $d_0(10)$ |
|---|---|---:|---:|---:|---:|---:|---:|
| $C_5$ | `q_3` / `q_4` / `s_d` | 3 / 2 / 3 | 3 / 3 / 4 | 4 / 4 / 4 | 5 / 4 / 5 | 6 / 5 / 6 | 7 / 7 / 7 |
| $C_7$ | `q_3` / `q_4` / `s_d` | 3 / 2 / 4 | 4 / 3 / 5 | 5 / 4 / 6 | 6 / 5 / 7 | 8 / 7 / 9 | 10 / 9 / 10 |

- **Direct check ($d = 2..12$, $C_7$, 8 3-vertex & 6 4-vertex configs):** minimum Boolean event probability is **`0.0`** (non-independent sets); minimum $p_S(S)/q_{|S|}(S)$ on independent triples/quadruples is **`1.0`** (exact); minimum 3-body SSA $\ge -4.4\times 10^{-17}$, Shearer $\ge +1.5\times 10^{-13}$, MI $\ge +1.5\times 10^{-13}$.
- **$\alpha(G[S])$ and $y$-space:** For $d = 1..5$, $\mu_1(q_3) = \beta_3 \vartheta^d$ stays strictly below known lower bounds `[3, 10, 33, 108, 367]`. For cube indicators $y_u = \sum_{c\in\{0,1\}^d} x_{u+c}$, $\mathbb{E}[y_0] = \beta_k (2\alpha_1)^d$ decays exponentially ($2\alpha_1 = 0.947905$ on $C_7$, $0.894427$ on $C_5$).

---

## 2. Exact Cardinality Moments ($F_1..F_4$, $\mu_1..\mu_4$) & Model B Refutation

Expanding $\prod (1 - g_d)$ gives exact closed-form falling factorial moments (using $S_1 = \sum g_1 = \alpha_1^{-1}$, $T_{g_1} = \frac{1}{n}\sum \hat g_1^3$, $C_4 = \frac{1}{n}\sum \hat g_1^4$, $K_4^- = \sum g_1(g_1*g_1)^2$, $K_4 = \sum_{x,y,z} \prod g_1$):
$$\begin{aligned}
F_1 &= \beta T, \qquad F_2 = \beta^2(T^2 - T), \qquad F_3 = \beta^3\big(T^3 - 3T^2 + 3T - T\tau^d\big), \\
F_4 &= \beta^4\big(T^4 - 6T^3 + 15T^2 - 4T^2\tau^d - 16T + 3Tc_4^d + 12T\tau^d - 6Tk_m^d + Tk_4^d\big),
\end{aligned}$$
where $T = \vartheta^d$, $\tau = \alpha_1^2 T_{g_1}$ (**`1.291796`** on $C_5$, **`1.148291`** on $C_7$ — the exact Chunk 6 exponent!), $c_4 = \alpha_1^3 C_4$ (`1.360680` / `1.808887`), $k_m = \alpha_1^3 K_4^-$, $k_4 = \alpha_1^3 K_4$ (`1.000000` / `2.522106`). Brute-force verification: `max_abs_err <= 1.14e-15` ($C_5^1$), `3.11e-15` ($C_7^1$), `max_rel_err_scaled = 6.03e-16` ($C_5^2$).

- **Raw $q_k$ asymptotics (80-digit `Decimal`, $d = 1..30$):**
  - $\mu_1 = \beta_k \vartheta^d$, $\operatorname{Var}(|I|) = \beta_k(1-\beta_k)\vartheta^d$, $m_3 = \beta_k(1-\beta_k)(1-2\beta_k)\vartheta^d - \beta_k^3 \vartheta^d \tau^d$.
  - **Skewness** decays as $(\tau/\sqrt{\vartheta})^d$ (`0.863876^d` on $C_5$, `0.630428^d` on $C_7$) $\to 0$; **kurtosis** $\to 3$ (Gaussian limit).
  - **Finite-$d$ Pearson / Hankel $H_2$ violation:** $q_3$ on $C_5$ gives `kurt - skew^2 - 1` = **`-0.02779`** ($d=3$) and **`-0.09544`** ($d=4$), then recovers to `+0.02325` ($d=5$) $\to +2.0000$. $q_4, q_5$ on $C_5$ and all $q_3, q_4, q_5$ on $C_7$ stay strictly positive for all $d \ge 1$.
  - **Hausdorff `M_1, M_2, M_3` on $[0, \vartheta^d]$ & conditional-on-$x_0=1$ Stieltjes(`X-1 | x_0=1`):** strictly positive for all $d = 1..30$ on both $C_5$ and $C_7$.
- **Exact Model B Killer (`PROVED`, all $d \ge 1$, zero decay):** Interpreting $q_k$ as a mixture $(1 - \beta_k)\delta_\emptyset + \beta_k \nu$ with $\mu_1(\nu) = \vartheta^d$ forces $q_m(\nu) = q_m(q_k)/\beta_k$ ($m \ge 1$), giving
  $$\frac{\operatorname{Var}_\nu(|I|)}{\mu_1(\nu)^2} = -(1 - \beta_k)\big(1 - \vartheta^{-d}\big) \xrightarrow{d\to\infty} -(1 - \beta_k) < 0$$
  ($C_7$: **`-0.408991`** for `q_3`, **`-0.650708`** for `q_4`, **`-0.793565`** for `q_5`; $C_5$: **`-0.276393`** for `q_3`, **`-0.476393`** for `q_4`).

---

## 3. Positivity, `M_2`, `L(1-y_0)`, and Fourier `Qhat[0, ξ]`

- **Entrywise positivity ($q_3$ on $C_7$, $d = 1..20$):** $1 - \beta_3 \alpha_1^d c^2$ rises from `+0.198062` ($d=1$) to `+0.999999` ($d=20$); $1 - 3\beta_3\alpha_1^d$ rises from `+0.159669` to `+0.999999`.
- **Full degree-2 Lasserre `M_2`:** `q_4` is **strictly PD** on $C_5^1$ (`+8.54e-3`), $C_5^2$ (`+1.51e-3`), $C_7^1$ (`+8.72e-3`), $C_7^2$ (`+1.59e-3`). `q_3_ext` fails on $C_5^2$ (`-2.00e-4`, `#neg=1`) and passes $C_7^2$ (`+5.08e-4`). `s_d` ($\beta=1$) fails on all four (`-8.15e-2`, `-6.74e-2`, `-1.38e-1`, `-1.46e-1`).
- **Exact `L(1 - y_0)` Schur complement ($\operatorname{Schur}/x_0$ on non-cube vertices, with exact diagonal $Q_{a,u,u} = p_{u-a}$):** strictly PD and **monotonically increasing with $d$** for both `q_3` and `q_4`:
  - $C_5$ `q_3`: `+0.079427` ($d=1$) $\to$ `+0.090571` ($d=2$) $\to$ `+0.110441` ($d=3$) $\to$ `+0.128922` ($d=4$).
  - $C_7$ `q_3`: `+0.167636` ($d=1$) $\to$ `+0.180577` ($d=2$) $\to$ `+0.193317` ($d=3$).
  - $C_7$ `q_4`: `+0.410061` ($d=1$) $\to$ `+0.423586` ($d=2$) $\to$ `+0.436322` ($d=3$).
- **Exact closed-form `Qhat[0, ξ]/phat[ξ]` on $C_7$ `q_3`:** verified against 2D FFT at $d=1, 2$ (`< 1e-12`). Across $B_0(1,0..0)$, $B_1(3,0..0)$, and $B_d(3..3)$, `Qhat[0,ξ]/phat[ξ] = μ_1 + O(1)` (e.g., at $d=10$, $\mu_1 = 95482.18$, values are `95479.93`, `95482.22`, `95482.50` — all far below $\vartheta^{10} = 161557.90$).

---

## 4. Exact $G_{N[0]}$ Tensor-Embedding Theorem (`PROVED`, All $d \ge d_0$)

**Theorem 2 (Exact Monotonicity of $\beta_k^*(C_n^{\boxtimes d})$):** For $n \in \{5, 7\}$, the $3\times 3$ submatrix $G_{N[0]} = (g_1(a-b))_{a,b\in\{0,1,n-1\}}$ has exact unit-norm eigenvector $e = (2\cos(\pi/n), 1, 1)^T / \sqrt{4\cos^2(\pi/n)+2}$ with eigenvalue **exactly $\alpha_1^{-1}$** (residual `2.22e-16` on $C_5$, `7.77e-16` on $C_7$).

For any independent set $A \subset \mathbb{Z}_n^{d_0}$ of size $r$ and the normalized Schur matrix of $L(x_A)$ (at level $m = r + 2$), $\operatorname{Mat}^{(d)}(A)_{v,w} = \delta_{v,w} f_v - \beta \alpha_1^d f_v f_w g_d(v-w)$, embedding $\tilde A = \{0\}^{d-d_0}\times A$ and $w = e^{\otimes(d-d_0)}\otimes z$ on $N[0]^{d-d_0}\times W_A \subseteq W_{\tilde A}$ satisfies the **exact equality** (zero approximation, all $d \ge d_0$):
$$w^T \operatorname{Mat}^{(d)}(\tilde A) w = z^T \operatorname{Mat}^{(d_0)}(A) z.$$
Hence $\beta_k^*(C_n^{\boxtimes d})$ is **non-increasing in $d$** for every $k \ge 4$.

| Lift | Family | $\beta$ | $A\setminus\{0\}$ | $\lambda_{\min}(\operatorname{Mat}^{(d_0)})$ | Lifted $w^T\operatorname{Mat}^{(d_0+1)}w$ | Exact Diff | $\beta^*$ UB (all $d \ge d_0$) | Verdict |
|---|---|---:|---|---:|---:|---:|---:|---|
| $C_5^2 \to C_5^3$ | `q_3_ext` ($m=4$) | `0.723607` | `(2,2)` | **`-0.237993`** | `-0.237993` | `1.39e-16` | **`0.643427`** | **`PROVED` all $d \ge 2$** |
| $C_7^2 \to C_7^3$ | `q_3_ext` ($m=4$) | `0.591009` | `(3,3)` | `+0.061989` | `+0.061989` | `3.40e-16` | `0.613263` | *(needs $d_0=3$)* |
| $C_7^3 \to C_7^4$ | `q_3_ext` ($m=4$) | `0.591009` | `(0,3,3)` | **`-0.012029`** | `-0.012029` | `3.47e-16` | **`0.587046`** | **`PROVED` all $d \ge 3$** |
| $C_5^3 \to C_5^4$ | `q_4_ext` ($m=5$) | `0.523607` | `(2,2,0),(0,2,2)` | **`-0.061949`** | `-0.061949` | `9.71e-16` | **`0.511457`** | **`PROVED` all $d \ge 3$** |

*(Scope honesty: Theorem 2 refutes the next-level extension $m = k+1$ at constant $\beta_k$; it does NOT refute $q_k$ restricted to $m \le k$.)*

---

## 5. Calibration Against 5 Exact Zero-Conflict Witnesses

All 5 witnesses were verified for exact zero conflicts and satisfy every valid inequality tested ($\operatorname{Var} = 0$, $\det H_2 = 0$, Hausdorff `M_1..M_3 = 0`, `Qhat[0,ξ]/(M phat[ξ]) = 1.0`, local realizability for all $S$, and bispectrum CS $\le 1$):

| Witness | $n, d$ | $M$ | Zero-Conflict | `max\|f̂_nz\|/M` | `B_0` Energy Frac |
|---|---|---:|---|---:|---:|
| `C5_4_kf` | 5, 4 | 25 | `True` | `1.000000` *(sharp)* | — |
| `C7_d3_M33` | 7, 3 | 33 | `True` | `0.697720` | `0.074339` |
| `C7_d4_M108` | 7, 4 | 108 | `True` | `0.684613` | `0.069286` |
| `C7_d5_M367` | 7, 5 | 367 | `True` | `0.674063` | `0.059929` |
| `C7_d4_rand_greedy_M82` | 7, 4 | 82 | `True` | `0.320562` | `0.135467` |

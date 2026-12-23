# Chair T2 Memo — Asymptotic Analysis, `u_1`-Face $\mathcal{P}_n$, Entropy $R_\varphi$, & Hybrid Mechanisms

**Convocation:** `2026-12-23_adversarial-theoretical-synthesis` (Chair 2 of 4, strictly sequential)  
**Scope:** High-dimensional analytic shape of $C_7^{\boxtimes d}$, exact survival mechanism & failure risks of $R_\varphi$ on $\mathcal{P}_n = \Delta \cap \ker(A_n)$, rigorous audit of Chair T1's `Alpha-Audit`/`exp206` claim, Track M (`S6`) naming-collision catch & bridge to $\mathcal{P}_n$, `C_1/SP/G2` vs. direct interval entropy floor, and 3 concrete build-from mechanisms.  
**Corridor (unchanged):** `3.2588407547461085` (`computer-assisted (exact)`, `C23` `d=700`) $\le \Theta(C_7) \le \vartheta(C_7) = \frac{7}{1+2u_1} =$ `3.3176672073940954` (`proved (Lean)`, `ShannonC7/LovaszC7.lean`), where $u_1 = \frac{1}{2\cos(\pi/7)} = 0.5549581320873712$ satisfies $u_1^3 - 2u_1^2 - u_1 + 1 = 0$.  
**Honesty tags:** `proved (Lean)` · `proved (written)` · `computer-assisted (exact)` · `numerical` · `refuted/closed` · `conjecture`.

---

## Executive Headline Findings

1. **Exact microscopic reason `R_\varphi` survived 102 phases while `R_2`, `R_J`, `R_{\mathrm{full}}` collapsed (`proved (written)` + exact scalar verification):** On every conditional row $q_i(y_i \mid X = x, Y_{<i} = y_{<i})$ (support $\le 3$ inside $x_i + \{-1, 0, +1\}$), the exact 3-symbol collision-entropy minimum $\varphi_3(C)$ touches $-\ln C$ **only** at $C \in \{1, 1/2, 1/3\}$, is **concave on both $[1/3, 1/2]$ and $[1/2, 1]$** with a sharp V-shaped cusp at $C = 1/2$ and a **vertical tangent $\varphi_3'(1^-) = -\infty$** (versus $(-\ln C)'|_{1} = -1$). Consequently, `R_\varphi` incurs **zero loss** on every tilted 2-symbol fiber `{0, ±1}` (vs. `0.0372` nats loss for `R_2`) and **6.4× less loss** on `{-1, 0, +1}` (`0.0067` vs. `0.0430` nats), with up to **`+0.129` nats/coordinate** advantage on asymmetric completion-weighted rows near $C \in [0.7, 0.9]$. **Crucial caveat:** `R_\varphi` is *not* immune at larger $n$ — it vanishes identically on any $\vartheta^n$-attaining code ($C_5^{\boxtimes 2k}$), drops to recurrence rate `0.04507546`/coord ($\sim 5\times$ below the product floor `0.224005`), and **must** fail if $\Theta(C_7) = \vartheta(C_7)$.
2. **Exact algebraic catch in Phase 97 (`proved (written)`):** The Phase-97 linear `F_2` recurrence fixed point `p* = 0.5260475418008436` equals **$\frac{2u_1}{1+2u_1} = 0.5260475418008435$** identically — the exact move probability $\Lambda$ of the full 3-symbol tilted fiber `{-1, 0, +1}` at $s = u_1$.
3. **Critical correction to Chair T1 Headline #2 (`proved (written)` + exact scalar check at $d = 1, 2$):** Chair T1 claimed that `Alpha-Audit`'s closed-form lift ($\vartheta_3^{S_3,+}(C_7^{\boxtimes d}) \ge 0.591009048506\,\vartheta(C_7)^d$) lower-bounds the *entire active core* $(Z_a, Y_1, \lambda_{\mathrm{sum}}, \lambda_{\mathrm{row}})$ of `exp206`. **That is false as stated.** Direct verification against [`chunk1/alpha_audit/script.py`](../../2026-12-21_dual-frontier-axioms-agy/chunk1/alpha_audit/script.py) proves `Alpha-Audit`'s `s_d` lift:
   - **Violates `exp206`'s `lam_row` completeness equality** $\sum_{v \in W \setminus N[u]} T(u,v) = P(u)$ (at $d=2$, `row_sum / p_u` spans **`[5.197558, 5.367999]`** vs. `k - 2 = 4.505187`, off by **+15–19%** and orbit-dependent!).
   - **Violates `exp206`'s `G_2 = D - T >= 0`** (`min_eig(G_2) = -3.552935e-3` at $d=2$).
   - **Does satisfy `M_b = (1/N)I - P_{\mathrm{mat}} >= 0` for ALL $d \ge 1$ (`proved (written)` below)** when rescaled to $\sum_{u \in W} P(u) = 1/N$, and gives strictly positive `G_3` (`+0.369811`) and `G_4` (`+0.103885`) at $d=2$.
   - **Therefore Seam `S2` remains open specifically through `lam_row` (PVM completeness) and `G_2`, not just `G_3, G_4`!** And `Alpha-Audit` does **not** kill **T1-1** on $\mathcal{P}_d$ at $k = \vartheta^d$ (since `Alpha-Audit`'s lift has strictly positive $B_0\setminus\{0\}$ eigenvalue $x_0(1-\beta) > 0$, only attaining $k = \beta \vartheta^d$).
4. **Track M naming-collision catch (`proved (written)`):** [`socratic_step19_blackboard/track_m/TRACK_M_REPORT.md`](../../../research/06_socratic_steps/socratic_step19_blackboard/track_m/TRACK_M_REPORT.md) is **NOT** the mixed Lovász–Motzkin kernel $M_{d,k} = L_{u_1}^{\otimes(d-k)} \otimes Q_{C_7}^{\otimes k}$ (Seam `S6`) — it is Step 19's multi-frame union study (`G_710`, `G_712`, and powers over `C23` vertex sets, concluding `alpha = 367` OPT across all unions up to 1,642 vertices). The actual mixed kernel lives in [`stage26_theta_c7/frontier/cycle21_recovery/CYCLE21_UR1PP_REPORT.md`](../../../research/05_exact_theta_stages/stage26_theta_c7/frontier/cycle21_recovery/CYCLE21_UR1PP_REPORT.md).

---

## 1. Exact High-Dimensional Analytic Shape of $C_7^{\boxtimes d}$

### 1.1 Why Every 2-Point, Uncoupled, Additive-Combinatorial, and `R_2/R_J/R_{\mathrm{full}}` Bound Collapsed

All collapsed analytic/combinatorial relaxations fail because of **one shared geometric pathology of $C_7^{\boxtimes d}$**: the optimal Lovász face
$$\mathcal{P}_n \;=\; \operatorname{argmin}_{p \in \Delta(\mathbb{Z}_7^n)} p^\top W_{u_1}^{\otimes n} p \;=\; \Delta(\mathbb{Z}_7^n) \cap \ker(A_n) \;=\; \big\{p \in \Delta(\mathbb{Z}_7^n) : \hat{p}(\xi) = 0 \;\;\forall\,\xi \in B_0(n)\setminus\{0\}\big\},$$
where $B_0(n) = \{0, \pm 1, \pm 2\}^n$ and $\dim \mathcal{P}_n = 7^n - 5^n + 1$, admits **rich, low-conflict, non-independent-set measures** (including exact affine hitting-plane crystals $p = \mathrm{Unif}(K^\perp)$ with $K \cap B_0(n) = \{0\}$) that mimic true independent sets on **every** low-order statistic:

| Collapsed Family (Bucket) | Exact Failure Mechanism on $C_7^{\boxtimes d}$ |
|---|---|
| **2-point LP, RLT-2, Shor, `w3+w5` (`20, 25, 26, 41`)** | Only see pairwise autocorrelation $P(u)$ and $\hat{p}|_{B_0\setminus\{0\}} = 0$. The `u_1`-face $\mathcal{P}_n$ already hits $\max p_0 = \vartheta^{-n}$ and $\Phi_d = 1$ at $d \ge 3$ (degree-2 Shor) / $d \ge 4$ (RLT-2+Shor); `w3+w5` is now **proved** collapsed in exact $\mathbb{Q}(\rho)$ for all $d \ge 4$ (`Alpha-Audit`). |
| **Fixed-$k$ uncoupled Terwilliger / Lasserre (`27`)** | Conditioning on $k = O(1)$ vertices leaves a complement graph whose $\vartheta$ only drops by $O((3/7)^d)$: uncoupled $\vartheta_k(C_7^d)/\vartheta^d < 1$ requires $k(d) \ge (1 - o(1))(7/3)^d$. |
| **$T_\rho$, $U^2$/Gowers $U^3$, $L^{2q}$, Kelley–Meka (`9, 12, 17, 35`)** | Pure Parseval / eigenvalue-magnitude bounds ignore physical-space nonnegativity $p \ge 0$ (`1.9594^d` headroom in Bucket 09; `U^2/U^3` decay as $(3/7)^d$; flat zero-conflict sets refute universal Bohr peaking: `d=6, M=980, max|xhat|/M=0.1018`). |
| **Borell–Lieb reverse hypercontractivity & `SDPI` (`S31_1`, `45`)** | Tested on all of $\Delta(\mathbb{Z}_7^n)$ without conditioning on $\mathcal{P}_n$: flat mode $f = \mathbf{1}$ dominates tensorization constants, and single-letter SDPI gives $\eta = 1.043697 > 0.7419$ needed. |
| **Pointwise `1 - C` (`R_1`), `R_{\mathrm{full}}`, `R_J`, `R_2` (`45`)** | All drop the **non-quadratic entropy information** carried by tilted 2- and 3-symbol conditional rows $q_i(y_i \mid X = x, Y_{<i} = y_{<i})$ inside $x_i + \{-1, 0, +1\}$. |

### 1.2 Exact Microscopic Anatomy of `R_\varphi` vs. `R_2` on $\mathcal{P}_n$

For any $p \in \Delta(\mathbb{Z}_7^n)$, let $W_s = I + s A(C_7)$, $m_n(s) = p^\top W_s^{\otimes n} p$, $L_n = -\ln m_n(s)$, and define the tilted pair law $q(x, y) = p_x p_y W_s^{\otimes n}(x, y)/m_n(s)$ with overlap count $a(x, y) = \#\{i : y_i \ne x_i\}$ and mean edge density $\Lambda_n(s) = \mathbb{E}_q[a]/n$. By the exact chain rule (Phases 14–17):
$$H(p) - L_n \;=\; \sum_{i=1}^n \mathbb{E}_q\big[H(q_i)\big] - n \Lambda_n \ln(1/s) \;\ge\; R_\varphi(p) \;\ge\; R_2(p) \;\ge\; R_J(p),\qquad R_{\mathrm{full}}(p) \le H(p) - L_n,$$
where each conditional row $q_i(\cdot) = \Pr_q(Y_i = \cdot \mid X = x, Y_{<i} = y_{<i})$ is supported on **at most 3 symbols** ($x_i + \{-1, 0, +1\}$), $C_i = \sum_{y} q_i(y)^2 \in [1/3, 1]$, and $\varphi(C) = \varphi_3(C)$ is the exact minimum Shannon entropy on the 3-simplex at collision $C$:
$$R_\varphi(p) = \sum_{i=1}^n \mathbb{E}_q[\varphi_3(C_i)] - n\Lambda_n \ln(1/s), \qquad R_2(p) = \sum_{i=1}^n \mathbb{E}_q[-\ln C_i] - n\Lambda_n \ln(1/s), \qquad R_J(p) = \sum_{i=1}^n (-\ln \mathbb{E}_q[C_i]) - n\Lambda_n \ln(1/s).$$
*(Note: $\varphi_7(C) \equiv \varphi_3(C)$ for $C \in [1/3, 1]$, because the minimum-entropy distribution at a given collision always has at most $\lceil 1/C \rceil \le 3$ support points — attaining either 2-support $(p, 1-p, 0)$ for $C \ge 1/2$ or $(a, a, 1-2a)$ for $C \in [1/3, 1]$!)*

**Why `R_\varphi` dramatically beats `R_2` (`proved (written)`, verified numerically to 6 digits):**
1. **Concave-arch geometry & cusp:** $\varphi_3(C)$ agrees with $-\ln C$ **only** at $C \in \{1/3, 1/2, 1\}$. It is **strictly concave on both $[1/3, 1/2]$ and $[1/2, 1]$**, with a sharp downward V-cusp at $C = 1/2$ (`ln 2 = 0.693147`) and **infinite right-boundary slope** $\varphi_3'(1^-) = -\infty$ (since for $C = 1 - \epsilon$, $\varphi_3(1-\epsilon) \sim \frac{\epsilon}{2}\ln\frac{2}{\epsilon} \gg \epsilon \sim -\ln(1-\epsilon)$).
   - At $C = 0.99$: $\varphi_3 = 0.031613$ vs. $-\ln C = 0.010050$ (`+0.021562`, ratio **`3.145×`**).
   - At $C = 0.90$: $\varphi_3 = 0.206639$ vs. $-\ln C = 0.105361$ (`+0.101279`, ratio **`1.961×`**).
   - At $C = 0.80$: $\varphi_3 = 0.352127$ vs. $-\ln C = 0.223144$ (`+0.128983`, ratio **`1.578×`**).
   - At $C = 0.70$: $\varphi_3 = 0.477066$ vs. $-\ln C = 0.356675$ (`+0.120391`, ratio **`1.338×`**).
   - At $C = 0.45$: $\varphi_3 = 0.866813$ vs. $-\ln C = 0.798508$ (`+0.068306`, ratio **`1.086×`**).
2. **Exact 5 tilted fiber types at $s = u_1$ (`ln(1/u_1) = 0.5888626058`):** When $p = \mathrm{Unif}(K^\perp)$ is weighted by uniform completion counts across remaining coordinates, the 5 possible conditional row supports (shifted by $x_i$) contribute:

| Fiber support | $\Lambda_i$ | $C_i$ | $H(q_i) - t_i$ | $\varphi_3(C_i) - t_i$ | $\operatorname{conv}\varphi_3(C_i) - t_i$ | $(-\ln C_i) - t_i$ |
|---|---:|---:|---:|---:|---:|---:|
| `{0}` (stay det.) | `0.000000` | `1.000000` | `0.000000` | `0.000000` | `0.000000` | `0.000000` |
| **`{+1}` or `{-1}` (move det.)** | `1.000000` | `1.000000` | **`-0.588863`** | **`-0.588863`** | **`-0.588863`** | **`-0.588863`** |
| `{-1, +1}` (move binary) | `1.000000` | `0.500000` | `+0.104285` | `+0.104285` | `+0.104285` | `+0.104285` |
| **`{0, +1}` or `{0, -1}`** | `0.356896` | `0.540958` | **`+0.441449`** | **`+0.441449`** | `+0.426205` | `+0.404252` |
| **`{-1, 0, +1}` (full 3-sym)** | **`0.526048`** | `0.362994` | **`+0.746648`** | **`+0.739933`** | `+0.716685` | `+0.703599` |

*(Here $t_i = \Lambda_i \ln(1/u_1)$. Notice that **`0.526048`** is exact $\frac{2u_1}{1+2u_1} = 0.5260475418008435$, identically equal to Phase 97's recurrence fixed point `p*`!)*

On `{0, ±1}`, `R_\varphi` has **zero relaxation loss** (`R_2` loses `0.0372` nats); on `{-1, 0, +1}`, `R_\varphi` loses `0.0067` nats (**6.4× less** than `R_2`'s `0.0430` nats). On genuine hitting-plane crystals $K^\perp$, non-uniform completion counts in $y_{>i}$ push conditional rows into $C_i \in (0.55, 0.95)$ where $\varphi_3(C_i) - (-\ln C_i)$ peaks at **`+0.129` nats/coord**. Summing across $n$ coordinates explains both the **Phase 46 `n=12` split** (`R_2 = -0.091654`, `R_\varphi = +0.631184`, `H - L = +1.176139`) and the persistent `n=48..60` separation (`n=60`: `R_\varphi = 2.713337` vs. `R_2 = 1.755967`, gap `+0.0160`/coord).

### 1.3 Could `R_\varphi` Still Be Merely Finite-Horizon Stronger (and Fail at Larger $n$)?
**Honest verdict: YES — there is NO proved structural barrier keeping `R_\varphi > 0` for all $n$ (`conjecture` / `open`).**
1. **Exact boundary vanishing (`proved (written)`):** On even powers of $C_5$, the uniform maximum-code law $p_C$ satisfies $p_C \in \mathcal{P}_{2k}$ with $H - L = 0$ and $\Lambda = 0$, hence **`R_\varphi(p_C) = 0` identically**. More generally, if $\Theta(C_7) = \vartheta(C_7)$, then R30-1 forces $H(p_n) - L_n \to 0$ on a sequence of near-codes, which **forces** $\liminf_{n\to\infty} \min_{\mathcal{P}_n} R_\varphi(p)/n = 0$.
2. **Large empirical erosion already visible:** `R_\varphi/n` drops from `0.05083` (`n=3`) to `0.04508` (`n=42`), and the linear `F_2` recurrence rate sits at $\gamma_{21} = 0.04507546$/coord — already **5× below** the conjectured product entropy floor `0.224005`/coord!
3. **Why `R_\varphi` can go $\le 0$ even if $\Theta(C_7) < \vartheta(C_7)$:** Remember `R_2` stayed strictly positive through $n=3, 6, 9$ (even having a third-moment interval certificate `>= 0.006262` at the $n=9$ baseline!) before suddenly turning negative (`-0.091654`) at $n=12$. Two structural vulnerabilities remain completely unblocked in `R_\varphi`:
   - **Order dependence & blind move indicator:** $\varphi_3(C_i)$ does **not** know $\alpha_i = \Pr_q(Y_i \ne X_i \mid X, Y_{<i})$. For a 2-support row $(1-\epsilon, \epsilon, 0)$, `{0, +1}` contributes $h_2(\epsilon) - \epsilon \ln(1/u_1) > 0$, whereas **`{+1, -1}`** (same $C_i$, same $\varphi_3(C_i)$!) contributes $h_2(\epsilon) - \ln(1/u_1) \to -0.5889$!
   - **Non-crystal / non-linear distributions in $\mathcal{P}_n$:** Phases 14–102 focused overwhelmingly on **linear `F_2` hitting-plane crystals** $K^\perp$. Arbitrary extreme points of $\mathcal{P}_n$ (dimension $7^n - 5^n + 1$) and nonlinear codes/mixtures have **not** been stress-tested at $n = 12..42$ — and any sequence concentrating mass on `{+1}`/`{-1, +1}` in late coordinates after front-loading entropy into early coordinates hits `R_\varphi`'s exact blind spot.
   - **Phase-101/102 scope warning:** The `F_2` recurrence no-go theorems (`PHASE100–102`) close only rank-1/rank-$\ge 2$ linear `F_2` maps on three specific kernels (`n21, n24new, n30new`) and **do not** prove `R_\varphi/n >= gamma_21` on $\mathcal{P}_n$. (And global `P1max` remains open after the `t[0]=0` BnB retraction.)

---

## 2. Direct Mathematical Bridge (`S1` × `S2` × `S6`)

### 2.1 Rigorous Audit of Chair T1's `Alpha-Audit` / `exp206` Claim & Consequences for `T1-1` / `T1-2`

Comparing Chair T1's extracted `exp206` primal equations side-by-side against [`chunk1/alpha_audit/script.py`](../../2026-12-21_dual-frontier-axioms-agy/chunk1/alpha_audit/script.py) (`x_0 = k/N = \beta \alpha_1^d`, $p_u = k(k-1) P_u$, $q(0,u,v) = k(k-1)(k-2) T(u,v)$ for $u \ne v$):

| `exp206` Constraint | Exact Equivalent in `Alpha-Audit` Variables | Holds on `Alpha-Audit`'s Closed-Form `s_d` Lift? | Status |
|---|---|---|---|
| **`M_a = (1/N)I + (k-1)P_mat >= 0`** | $P_{\mathrm{all}} \succeq 0$ (implied by $M_1 = \begin{pmatrix}1 & x_0\mathbf{1}^\top\\ x_0\mathbf{1} & P_{\mathrm{all}}\end{pmatrix} \succeq 0$) | **YES**, strictly PD (`>= (1-\beta)/N`) for all $d \ge 1$ | `proved (written)` |
| **`G_1 = D + (k-2)T >= 0`** | $Q_U \succeq 0$ (implied by $M_0 = Q_U - \frac{1}{x_0}p_U p_U^\top \succeq 0$) | **YES**, for all $d \ge 1$ | `proved (written)` |
| **`lam_sum`: $\sum_{u\in W} P(u) = 1/N$** | $\sum_{u\in W} p_u = (k-1) x_0$ | **NO** directly (`\beta(\vartheta^d - 1) x_0 = (k-\beta)x_0 > (k-1)x_0`), **YES** after rescaling $P \leftarrow \frac{s_d}{N(\vartheta^d - 1)}$ | `proved (written)` |
| **`lam_row`: $\sum_{v\in W\setminus N[u]} T(u,v) = P(u)$** | **$\sum_{v\in W\setminus N[u]} q(0,u,v) = (k-2) p_u$** | **NO!!** At $d=1$: ratio $\in [0.7138, 0.8019]$ vs. $k-2 = -0.0392$. At $d=2$: **ratio $\in [5.1976, 5.3680]$ vs. $k-2 = 4.5052$ (+15–19%, non-constant across orbits!)** | **`refuted` on `s_d` (`numerical` exact check)** |
| **`M_b = (1/N)I - P_mat >= 0`** | $\hat{P}(\chi) \le 1/N$ for all $\chi$ | **YES for ALL $d \ge 1$** after normalizing $\sum_W P = 1/N$! Proof below. | `proved (written)` |
| **`G_2 = D - T >= 0`** | $\operatorname{diag}(p_U) - \frac{1}{k-2} Q_{\mathrm{off}} \succeq 0$ | **NO at $d=2$:** `min_eig(G_2) = -3.552935e-3` | `numerical` (exact `s_d`) |
| **`G_3, G_4 >= 0`** (complement localizer) | $(k-1)x_0 I - p_U \pm (\text{factor})(P_W - T) \succeq 0$ | **YES at $d=2$:** `G_3 >= +0.369811`, `G_4 >= +0.103885` | `numerical` (exact `s_d`) |

**2-line proof that `M_b >= 0` for all $d \ge 1$ (rescaled `s_d`):** Setting $P_u = \frac{s_d(u)}{N(\vartheta^d - 1)}$ makes $\sum_{u \in W} P_u = \frac{1}{N}$ identically (`lam_sum` exact, $\lambda_0(M_b) = 0$). For every $\chi \neq 0$, `Alpha-Audit`'s formula gives $\hat{s}_d(\chi) = 1 - \prod_{j:\chi_j \neq 0}(1 - \hat{s}_1(\chi_j))$ with $1 - \hat{s}_1(\pm 3) = -0.8411663963$ and $1 - \hat{s}_1(\pm 1, \pm 2) = +1$. Thus $\hat{s}_d(\chi) \le 1 + 0.8411663963 = 1.8411663963 < \vartheta^d$ for all $d \ge 1$, giving
$$\lambda_\chi(M_b) = \frac{1}{N}\left(1 - \frac{\hat{s}_d(\chi) - 1}{\vartheta^d - 1}\right) \;\ge\; \frac{1}{N}\left(1 - \frac{0.8411663963}{\vartheta^d - 1}\right) \;\ge\; \frac{0.637063}{N} \;>\; 0 \qquad \forall d \ge 1,\;\chi \neq 0. \qquad \square$$

**Exact consequences for Chair T1's proposals:**
1. **Correction to T1 Headline #2:** Because `Alpha-Audit`'s `s_d` lift **does not satisfy `lam_row`** ($\sum_{v \in W\setminus N[u]} T(u,v) = P(u)$) — which is **literally the single largest sign-split dual variable in `exp206`** ($\lambda_{\mathrm{row}} \in [-50{,}300, +20{,}751]$!) — `Alpha-Audit` does **NOT** prove that `exp206`'s active core $(M_a, G_1, \lambda_{\mathrm{sum}}, \lambda_{\mathrm{row}})$ is bounded below by `0.591009 * vartheta(C_7)^d`. **Seam `S2` stays genuinely open via `lam_row` + `G_2` (in addition to `G_3, G_4`)!**
2. **Impact on T1-1 (signed-3-point `G_1` on $\mathcal{P}_d$):** `T1-1` is **NOT** killed by `Alpha-Audit` for two independent reasons: (a) at $k = \vartheta^d$ ($\beta = 1$), `Alpha-Audit`'s lift requires strictly positive $B_0\setminus\{0\}$ eigenvalue $x_0(1-\beta) > 0$ and fails $M_0$ because $\beta s_u/\alpha_1^d$ hits $c = 1.692021 > 1$; and (b) `T1-1` enforces `lam_row`, which `s_d` violates. Even better: `T1-1` can be **strengthened directly** by coupling `G_1` with `exp206`'s `lam_row` *and* the exact `R_\varphi` stay/move collision variables (see **Mechanism T2-2** below).
3. **Impact on T1-2 (testing $M_b, G_2, G_3, G_4$ on `s_d`):** Already **answered** at $d=1, 2$ above! `M_b` is proved `>= 0` for all $d \ge 1$; `G_3, G_4` are strictly positive at $d=2$; **`G_2` fails (`-3.55e-3`) and `lam_row` fails (+15–19%)**. Therefore the decisive `T1-2` test is **not** evaluating `G_3, G_4` on the unadjusted `s_d` lift — it is testing whether **any** `T` (free in sign) satisfying `lam_row` + `G_1 >= 0` + `G_2 >= 0` lifts to $\beta\,\vartheta^d$ for growing $d$, and checking `exp206` on `Circ(45;{1,13})`, `Circ(47;{1,13})`, and $Q_H$.

### 2.2 Track M (`S6`) × $\mathcal{P}_n$ × `R_\varphi` (and Naming-Collision Catch)

- **Naming collision caught:** `archive_search.py` for `socratic_step19_blackboard/track_m` returns [`TRACK_M_REPORT.md`](../../../research/06_socratic_steps/socratic_step19_blackboard/track_m/TRACK_M_REPORT.md), which is **Step 19's multi-frame union campaign** (`I ∪ X = 702`, `G_710`, `G_712`, `K`-frame unions up to 1,642 vertices; $\vartheta^{1/5}$ reaches `3.26125` via ports, yet $\alpha = 367$ OPT and squares stay `134,753 = 367^2 + 64`). It has **nothing** to do with the mixed kernel $M_{d,k}$.
- **Actual Track M (`S6`) definition** ([`CYCLE21_UR1PP_REPORT.md`](../../../research/05_exact_theta_stages/stage26_theta_c7/frontier/cycle21_recovery/CYCLE21_UR1PP_REPORT.md)):
  $$M_{d,k}(\beta) = L_{u_1}^{\otimes(d-k)} \otimes (I + \beta A(C_7))^{\otimes k} \;\;(\beta \ge 1), \qquad \Psi_{d,k}(C_7; \beta) = \Big(\min_{p \in \Delta(V^d)} p^\top M_{d,k}(\beta)\, p\Big)^{-1},$$
  with $\Theta_{\mathrm{mix}}(\theta) = \lim_{k/d\to\theta} \Psi_{d,k}(C_7)^{1/d}$ satisfying $\vartheta^{1-\theta}\Theta^\theta \le \Theta_{\mathrm{mix}}(\theta) \le \min\big(\vartheta, (7/2)^{1-\theta}\Theta^\theta\big)$.
- **Exact mathematical link to $\mathcal{P}_n$ and `R_\varphi` (`proved (written)`):**
  Take $\beta = u_1^{-(d-k)}$ (where `Thm U21-1` proves $\Psi_{d,k}(C_7; \beta) \equiv \Psi_{d,k}^\infty(C_7)$ identically!). At this $\beta$, **all cross-fiber edges vanish**, so any minimizer $p(x, z)$ ($x \in \mathbb{Z}_7^{d-k}$, $z \in \mathbb{Z}_7^k$) decomposes as a mixture $p(x, z) = \sum_{z \in S} w_z\, p_z(x)$ supported on an **independent set** $S_x \subseteq C_7^{\boxtimes k}$ on every $x$-slice, with energy
  $$\langle p, M_{d,k}^\infty p \rangle \;=\; \sum_{z, z' :\, z \not\sim z'} \sqrt{w_z w_{z'}}\,\langle p_z, L_{u_1}^{\otimes(d-k)} p_{z'} \rangle.$$
  In particular, **whenever $p_z \in \mathcal{P}_{d-k}$** (the exact `u_1`-face!), $\langle p_z, L_{u_1}^{\otimes(d-k)} p_{z'} \rangle = \vartheta^{-(d-k)}$ identically, so $M_{d,k}^\infty$ reduces to Motzkin–Straus on $C_7^{\boxtimes k}$ yielding $\vartheta^{d-k} \alpha(C_7^{\boxtimes k})$. **Beating $\vartheta^{d-k} \alpha(C_7^{\boxtimes k})$** (as `(2,1) = 7 + \vartheta`, `(3,1) = 34.598`, `(5,3) = 368.749` do!) happens **precisely when slice distributions $p_z$ step *off* $\mathcal{P}_{d-k}$** onto `u_1`-face perturbations so that `B_0`-modes interfere destructively across non-adjacent $z, z'$!
  Conversely, applying the chain rule to the $L_{u_1}^{\otimes(d-k)}$ coordinates gives:
  $$H(p) + \ln \langle p, M_{d,k}^\infty p \rangle \;=\; \underbrace{H(p_Z) - \text{slice term}}_{\text{code entropy on } C_7^k} + \underbrace{H(p_{X|Z}) + \ln\langle p, M_{d,k}^\infty p\rangle}_{\text{exact } \mathcal{P}_{d-k}\text{ entropy gap!}}.$$
  Thus an **all-$n$ `u_1`-face entropy floor** $H(p) - n\ln\vartheta \ge cn$ (Seam `S1`) is strictly stronger than Track M, while as [`2026-12-18_c1-sp-stress-test`](../../2026-12-18_c1-sp-stress-test/README.md) already noted, Track M has no known bounded finite-rank transfer operator at $(2r, r)$ (the 30-state matrix is fixed $d=2, k=1$ only). **Track M's live analytic question** is strictly whether the off-face interference of $p_z$ stays sub-$\vartheta^d$ at proportional $k/d \to \theta$ — e.g., by upgrading `Thm U21-2a/b`'s `K_2`-cover ($7/2$) to a $P_4$- or $C_7^2$-cover.

### 2.3 `C_1 >= 0` + `SP` + `G2` (`(u_1, 0.6]`) vs. Direct Interval Entropy Floor on $\mathcal{P}_n$

Per [`2026-12-18_c1-sp-stress-test/README.md`](../../2026-12-18_c1-sp-stress-test/README.md):
- **The valid sufficient chain is** $\Theta_n \ge 0 \implies C_1 \ge 0 \implies \Phi_n \ge 0 \iff \text{LC}$ ($s \mapsto \ln m_n(s)$ concave), which turns a **point** entropy floor $\Delta_n(s_0) \ge c$ into an **interval** floor $\int_{u_1}^1 \Lambda_n(s)\frac{ds}{s} \ge x_0(1 - u_1/s_0)$.
- **`C_1`, `LC`, and `G2` are NOT necessary:** A direct uniform interval floor $\Delta_n(s) \ge c > 0$ for all $s \in [s_1, s_2] \subset (u_1, 1)$ (or $\Phi(\eta) > 0$ for any $\eta > 0$!) **unconditionally implies** $\Theta(C_7) \le \vartheta \exp(-\int_{s_1}^{s_2} F_s^{-1}(c)\frac{ds}{s}) < \vartheta$ with **zero** `C_1`, **zero** `LC`, and **zero** `G2` (`G2` is merely an $n=2$ global-optimality gate).
- **Exact `B_0`-shell trapping identity (connecting `(u_1, 0.6]` directly to $\mathcal{P}_n$ — `proved (written)`):**
  At $s = u_1$, the eigenvalues of $W_{u_1}$ are $\lambda_0 = 7/\vartheta = 2.109916$, $\lambda_1 = 1.692021$ ($\times 2$), $\lambda_2 = 0.753020$ ($\times 2$), $\lambda_3 = 0$ ($\times 2$). Notice $\lambda_2/\lambda_0 = 0.356896 = u_1/(1+u_1)$ and $\lambda_1/\lambda_0 = 0.801938$. For **any** $p \in \Delta(\mathbb{Z}_7^n)$ with energy excess $\frac{1}{n}\ln(\vartheta^n \langle p, W_{u_1}^{\otimes n} p\rangle) \le \eta$ (in particular, **every** global minimizer $p_s$ for $s \in (u_1, 1]$, since $\vartheta^{-n} \le \langle p_s, W_{u_1}^{\otimes n} p_s \rangle \le m_n(s) \le 1/\alpha_n$ gives $\eta \le \ln(\vartheta/\alpha_n^{1/n}) \le 0.01787$, and even smaller near $u_1$!):
  $$\sum_{\xi \in B_0(n)\setminus\{0\}} \frac{\lambda_\xi(W_{u_1}^{\otimes n})}{\lambda_0^n}\, |\hat{p}(\xi)|^2 \;\le\; e^{n\eta} - 1, \qquad\text{where}\quad \hat{p}(\xi) = \sum_{x \in \mathbb{Z}_7^n} p_x \omega^{-\xi\cdot x}.$$
  Because $\frac{\lambda_\xi}{\lambda_0^n} \ge 0.356896^{w(\xi)}$ for Hamming weight $w(\xi)$ inside $B_0(n)\setminus\{0\}$, **every low-weight $B_0$ mode with $w(\xi) < \frac{\ln(7/\vartheta)}{\ln(\lambda_0/\lambda_2)}\,n = 0.724682\,n$ is strictly suppressed relative to total Parseval energy $\sum_\xi |\hat{p}(\xi)|^2 = 7^n\|p\|_2^2 \ge \lambda_0^n$**! This is the exact quantitative analytic bridge showing why `Phi(eta) > 0` (`u1-renyi2-stability`) — not `C_1` — is the true primitive target for Seam `S1`.
- **Calibration note (`C_5`):** On even powers of $C_5$, $\Delta_{2k}(s) = 0$ identically on $[u_1(C_5), 1]$ (no downward jump; uniform code laws are already minimizers at $u_1$). Thus a strict floor can only come from the **absence** of exact $\vartheta^n$-attaining codes — never from an unconditional entropy inequality ignoring $C_7$ vs. $C_5$.

---

## 3. Three Concrete, Brand-New Analytic / Entropic / Hybrid Mechanisms

*(All three passed dual prior-art lookup via `scripts/atlas_query.py` and `scripts/archive_search.py` before inclusion; exact queries and hits are recorded below.)*

---

### Mechanism T2-1 — Piecewise-Linear Convex-Envelope `R_{\mathrm{conv}\text{-}J}` & Exact Stay/Move–Chiral Decomposition on $\mathcal{P}_n$
- **Status:** `conjecture` (build-from upgrade of `R_\varphi` / Seam `S1`).
- **Exact definition / equations:**
  1. **Convex-envelope Jensen bound (`R_{\mathrm{conv}\text{-}J}`):** Since $\varphi_3(C)$ is concave on $[1/3, 1/2]$ and on $[1/2, 1]$ with chord slopes $-6\ln(3/2) \approx -2.432791 < -2\ln 2 \approx -1.386294$, its **exact lower convex envelope** on $[1/3, 1]$ is the 2-piece linear function
     $$\varphi_3^{\mathrm{conv}}(c) \;=\; \max\Big\{\, 2\ln 2\,(1 - c),\;\; \ln 3 - 6\ln\!\tfrac{3}{2}\,\big(c - \tfrac{1}{3}\big) \,\Big\}.$$
     By convexity and Jensen's inequality (valid for **every** $p \in \Delta(\mathbb{Z}_7^n)$, **every** $s > 0$, **every** ordering $\pi \in S_n$):
     $$H(p) - L_n \;\ge\; R_\varphi^{(\pi)}(p) \;\ge\; \sum_{i=1}^n \mathbb{E}_q\big[\varphi_3^{\mathrm{conv}}(C_i)\big] - n\Lambda_n\ln(1/s) \;\ge\; \sum_{i=1}^n \varphi_3^{\mathrm{conv}}\!\big(\mathbb{E}_q[C_i]\big) - n\Lambda_n\ln(1/s) \;=:\; R_{\mathrm{conv}\text{-}J}^{(\pi)}(p) \;\ge\; R_J^{(\pi)}(p).$$
     Crucially, $\varphi_3^{\mathrm{conv}}(c)$ **strictly beats $-\ln c$ on all of $(1/3, 1/2) \cup (1/2, 1)$** (e.g., at $c = 0.75$: `0.346574 > 0.287682`; at $c = 0.540958$: `0.636368 > 0.614414`), **yet** depends **only** on the scalar 2-replica conditional collision expectation $\mathbb{E}_q[C_i] = \Pr(Y_i^{(1)} = Y_i^{(2)} \mid X, Y_{<i}^{(1)} = Y_{<i}^{(2)})$! It can therefore be bounded by a **pure 2-slope linear dual** (`2^n` sign choices of which slope is active at each level — or uniform slope choice!) and sharpened by averaging/maximizing over $\pi \in S_n$: $R_{\mathrm{conv}\text{-}J}^{\mathrm{sym}}(p) = \max_{\pi \in S_n} R_{\mathrm{conv}\text{-}J}^{(\pi)}(p)$.
  2. **Exact zero-loss stay/move–chiral identity (eliminating `R_\varphi`'s blind spot):** Because every 3-symbol row $q_i = (q_-, 1-\alpha_i, q_+)$ has $q_- + q_+ = \alpha_i$, knowing $(\alpha_i, C_i)$ **determines $H(q_i)$ with ZERO loss** ($q_\pm = \frac{\alpha_i \pm \sqrt{2(C_i - (1-\alpha_i)^2) - \alpha_i^2}}{2}$), giving the **exact, ordering-summed identity**:
     $$H(p) - L_n \;=\; \sum_{i=1}^n \mathbb{E}_q\Big[\underbrace{h_2(\alpha_i) - \alpha_i\ln(1/s)}_{\text{binary stay/move}} \;+\; \underbrace{\alpha_i\, h_2\!\big(q_{i,+}/\alpha_i\big)}_{\text{chiral }\pm 1\text{ entropy}}\Big].$$
     Any lower bound separating the chiral term (which vanishes **only** on 1-sided moves `{0, ±1}` or `{±1}`) from the stay/move term directly closes `R_\varphi`'s `{+1}`/`{-1,+1}` blind spot (§1.3).
- **Which closed Bucket(s) & hidden assumption(s) it breaks:** Breaks **Bucket 45**'s collapse of `R_J` and `R_2` (which used $-\ln c$, strictly below $\varphi_3^{\mathrm{conv}}(c)$ on $(1/3,1/2)\cup(1/2,1)$ and blind to the V-cusp at $c=1/2$) AND eliminates `R_\varphi`'s single-ordering and blind-$\alpha_i$ assumptions (Phases 14–102). Also breaks the hidden assumption in `R_{\mathrm{rep}}` (Phase 16) that Jensen must be applied via $-\ln \mathbb{E}[Z]$ instead of the piecewise-linear convex envelope $\varphi_3^{\mathrm{conv}}$.
- **Prior-art lookup citations:**
  - `atlas_query.py --search "entropy"` $\to$ Buckets 07, 36, 42, 45 + `S1` (confirms no convex-envelope `R_{\mathrm{conv}\text{-}J}`).
  - `archive_search.py "conv_phi OR piecewise linear phi OR fiber type OR tilted fiber" --all` $\to$ 8 hits, all about piecewise-affine torus/packing maps (zero hits on $\varphi_3^{\mathrm{conv}}$).
  - `archive_search.py "chiral entropy OR h2(alpha) OR R_conv OR Harremoes OR 2 ln 2" --all` $\to$ 8 hits, about Stage 27 `[H2]` wrap-around bridge entropy and Stage 17 `WC2` (zero hits on $\varphi_3^{\mathrm{conv}}$ or the stay/move–chiral identity for $q_i$).
  - `archive_search.py "permutation average OR max over orderings OR convex envelope phi" --all` $\to$ zero hits on symmetrized $R_\varphi^{\mathrm{sym}}$.
- **Calibration Quartet check:**
  - **`C_5` & keyed-flat $C_5^{\boxtimes 4}$ ($M=25$):** **PASS** (exact $0.000000$ on every $5^m$-code law $p_C$ since $\alpha_i = 0, C_i = 1, \varphi_3^{\mathrm{conv}}(1) = 0$; never pushes $C_5^{2m}$ below $5^m$).
  - **`W32.3` / `P_6 = 3` / `H_8 = 3.301694`:** **N/A** as a standalone graph functional (this is a Seam `S1` entropy-gap relaxation on $\mathcal{P}_n$; uniform linear positivity $\ge cn$ implies $\Theta(C_7) < \vartheta(C_7)$ directly).
  - **`G0` ghost/null separation:** Separates exact zero-conflict codes (`0`) from flat uniform distributions (`n=3` uniform: `R_J` and `R_{\mathrm{conv}\text{-}J}` are strongly positive, `~0.70` nats/coord at $s = u_1$).
  - **`G_27` positive control:** Generalizes verbatim to any graph with bounded neighborhood size; on $G_{27}$ ($\alpha \le 7 < 9 = \vartheta$), the face-entropy gap is strictly positive (`>= ln(9/7) = 0.2513` at code laws; positive for all $p \in \mathcal{P}_n(G_{27})$ if `R_{\mathrm{conv}\text{-}J}` stays positive).
- **Exact smallest `< 30 s` falsifier:** Evaluate $R_{\mathrm{conv}\text{-}J}(p)$ (and $\max_\pi R_{\mathrm{conv}\text{-}J}^{(\pi)}(p)$) on **three exact saved witnesses**: (i) Phase 27 `n=6 K*` (`R_J = -0.020398`), (ii) Phase 46 `n=12` primary swap witness (`R_2 = -0.091654`, `R_J = -0.154220`, `R_\varphi = +0.631184`), and (iii) Phase 46 `n=12` witnesses B & D149. Simultaneously verify $\frac{1}{n}\sum_i \mathbb{E}_q[h_2(\alpha_i) - \alpha_i\ln(1/u_1)]$ vs. $\frac{1}{n}\sum_i \mathbb{E}_q[\alpha_i h_2(q_{i,+}/\alpha_i)]$ on those exact witnesses! If $R_{\mathrm{conv}\text{-}J} \le 0$ on `n=12`, it refutes the linear-dual Jensen relaxation immediately (leaving only non-Jensen `R_\varphi` / chiral separation).

---

### Mechanism T2-2 — `lam_row`-Enforced Signed-$T$ + `u_1`-Face 3-Replica Autocorrelation Hybrid (Upgraded `S1 × S2` Fusion)
- **Status:** `conjecture` (sharp upgrade of Chair T1's `T1-1` & `T1-2` after our `Alpha-Audit` catch).
- **Exact definition / equations:** On $\mathcal{P}_n = \Delta(\mathbb{Z}_7^n) \cap \ker(A_n)$, for any distribution $p \in \mathcal{P}_n$, its exact 2- and 3-point autocorrelations are $P(u) = \sum_x p(x)p(x+u)$ and $T(u,v) = \sum_x p(x)p(x+u)p(x+v)$. For an exact-$k$ independent set $p = \frac{1}{k}\mathbf{1}_I$, normalize $P(u) = \frac{1}{N}\frac{k}{k-1} \sum_x p(x)p(x+u)$ ($u \in W$) and $T(u,v)$ similarly so that **all** of the following hold simultaneously:
  $$\sum_{u \in W} P(u) = \tfrac{1}{N}\;(\lambda_{\mathrm{sum}}), \qquad \sum_{v \in W \setminus N[u]} T(u,v) = P(u)\;(\lambda_{\mathrm{row}}), \qquad \widehat{P}(\xi) = -\tfrac{1}{N(k-1)}\;\;\forall\,\xi \in B_0(n)\setminus\{0\},$$
  $$M_a = \tfrac{1}{N}I_N + (k-1)P_{\mathrm{mat}} \succeq 0, \qquad G_1 = D + (k-2)T \succeq 0, \qquad G_2 = D - T \succeq 0,$$
  with **$T \in \mathbb{R}^{S_3}$ free in sign** (tracial, no $T \ge 0$ required!). Notice the **exact collision-entropy coupling** to `S1`:
  $$P(0) \leftrightarrow \|p\|_2^2 = e^{-H_2(p)}, \qquad \text{and on the tilted } \mathcal{P}_n\text{ face, } T(u,v) \text{ directly encodes the 3-point expectation } \mathbb{E}_q[C_i] \text{!}$$
  - **Variant A (Feasibility / `Phi(eta)` dual for `S1`):** Replace $\widehat{P}(\xi) = -\frac{1}{N(k-1)}$ by $|\widehat{P}(\xi) + \frac{1}{N(k-1)}| \le \frac{\eta^2}{N(k-1)}$ (for $k = \vartheta^n$) and test infeasibility at $\eta = 0$ and small $\eta > 0$ — with **`lam_row` and `G_2` explicitly active** (since `Alpha-Audit`'s `s_d` lift fails **both** `lam_row` and `G_2`!).
  - **Variant B (Asymptotic `S2` binary test):** Maximize $k$ subject to $(M_a, M_b, G_1, G_2, G_3, G_4, \lambda_{\mathrm{sum}}, \lambda_{\mathrm{row}})$ with $T$ free in sign (no $B_0$ pin) on $C_7^{\boxtimes d}$ ($d=2,3,4$) and on the two Bucket 44 `F_del` counterexamples `Circ(45;{1,13})` and `Circ(47;{1,13})`, plus $Q_H$.
- **Which closed Bucket(s) & hidden assumption(s) it breaks:** Breaks **Bucket 25** (degree-2 RLT-2/Shor lacks $G_1, G_2$), **Bucket 41** (`w3+w5` is 2-point only), **Bucket 44**'s implicit $T \ge 0$ and unconstrained-row-sum assumption (we proved `Alpha-Audit`'s `s_d` lift fails `lam_row` by +15–19% and `G_2` by `-3.55e-3` at $d=2$!), and **Bucket 45** (2-point scalar collision relaxations). Note: bypasses **Stage 29 `Thm S29-A2.3`** because Variant A is used as a face-stability dual on $\mathcal{P}_n$ (not a multiplicative graph invariant), and Variant B targets the nonlinear-in-$k$ tracial moment cone.
- **Prior-art lookup citations:**
  - `atlas_query.py --search "Renyi"` $\to$ Buckets 03, 36 (no 3-color tracial autocorrelation hybrid).
  - `archive_search.py "S3-symmetric OR triple correlation AND ker(A_n) OR u1-face" --all` $\to$ 8 hits (`12_stages31-33.md` `Las 1.5`, `u1-renyi2-stability/README.md`, `W6_SP.md`) — confirms **no** test strips $T \ge 0$ while keeping `lam_row` + `G_2` + $B_0 = 0$.
  - `archive_search.py "theta_qc OR asymptotic quantum OR non-commutative u1" --all` $\to$ 8 hits (`S29_A_TRACIAL_SPECTRUM.md`, Bucket 49).
  - Direct verification of `chunk1/alpha_audit/script.py` (new finding of this memo!).
- **Calibration Quartet check:**
  - **`C_5` & keyed-flat $C_5^{\boxtimes 4}$ ($M=25$):** **PASS** (every exact $5^m$-code gives a feasible synchronous PVM $(P, T)$ at $\eta = 0$, $k = 5^m$, including keyed-flat $C_5^4$!).
  - **`W32.3` / `P_6 = 3` / `H_8 = 3.301694`:** Variant B yields valid upper bounds on $\alpha_{qc}(G)$ ($\alpha_{qc}(P_6) = 3$, $\alpha_{qc}(\overline{C_7}) = 2 \le 2.109916$, $\alpha_{qc}(H_8) \ge \alpha(H_8)$); Variant A is a Seam `S1` face-stability bound implying $\Theta(C_7) \le \vartheta e^{-\eta}$.
  - **`G0` ghost/null separation:** Hard $P|_E = 0$ excludes positive-conflict ghosts.
  - **`G_27` positive control:** Must refute $k = 9$ at $\eta = 0$ (and yields $\alpha_{qc}(G_{27}) \le 7 < 9$ if tight at $\Theta$).
- **Exact smallest `< 30 s` falsifier:**
  1. **For Variant A (`S1 × S2`):** Solve $B_3$-symmetrized $(M_a, G_1, G_2, \lambda_{\mathrm{sum}}, \lambda_{\mathrm{row}}, B_0 = 0)$ at $d = 3$ ($N=343, m=316, k = \vartheta^3 = 36.517283$, runs in `< 15 s` matching `exp211`'s block size!). If feasible at $\eta = 0$, signed-$T$ + `lam_row` + `G_2` does not separate $\mathcal{P}_3$ from $k = \vartheta^3$ — immediately move to $d=4$ (compare to classical `P_4(\vartheta)`!) or add `T >= 0` on $\mathcal{P}_3$.
  2. **For Variant B (`S2`):** Run `exp206`'s exact 6-block SDP (continuous $k$, `T` free) on `Circ(45;{1,13})` and `Circ(47;{1,13})` (checks whether `lam_row` + signed-$T$ preserves the `F_del` violation!) and on $Q_H$ (`vartheta = 5.216755`). Simultaneously check if adding `lam_row` to `Alpha-Audit`'s `s_d` formulation forces $\max k / \vartheta^d$ to decay at $d = 2, 3, 4$.

---

### Mechanism T2-3 — `B_0`-Shell-Conditioned Entropy / Uncertainty Dual for `Phi(eta)` on $(u_1, 0.6]$ (Rigorous SOS/Convex Replacement of SLSQP)
- **Status:** `conjecture` (upgrades [`2026-12-18_u1-renyi2-stability`](../../2026-12-18_u1-renyi2-stability/README.md) §4 from exploratory SLSQP to a dualizable analytic framework).
- **Exact definition / equations:** In [`2026-12-18_u1-renyi2-stability`](../../2026-12-18_u1-renyi2-stability/README.md), $\Phi(\eta) = \liminf_{n\to\infty}\min_p \big\{\frac{H(p) + \ln\langle p, W_{u_1}^{\otimes n} p\rangle}{n} : \frac{1}{n}\ln(\vartheta^n \langle p, W_{u_1}^{\otimes n} p\rangle) \le \eta\big\}$ satisfies $\Phi(\eta) > 0 \implies \Theta(C_7) \le \vartheta e^{-\eta} < \vartheta$, yet was **only** probed by heuristic SLSQP at $n = 1, 2$ (no dual/SOS lower bound, no Fourier-shell reformulation!). Using our exact `B_0`-shell trapping identity (§2.3), replace the single quadratic energy constraint by its **exact spectral decomposition** into low-weight $B_0$-shells:
  $$\Phi_n^{\mathrm{spec}}(\eta) \;:=\; \min_{p \in \Delta(\mathbb{Z}_7^n)} \Big\{ \frac{H(p) - n\ln\vartheta + n\eta}{n} \;:\; \sum_{\xi \in B_0(n)\setminus\{0\}} \frac{\lambda_\xi(W_{u_1}^{\otimes n})}{\lambda_0^n}\, |\hat{p}(\xi)|^2 \;\le\; e^{n\eta} - 1,\;\; \text{and } \forall w \le 0.7247 n:\; \sum_{\substack{\xi \in B_0\setminus\{0\}\\ w(\xi)=w}} |\hat{p}(\xi)|^2 \le (e^{n\eta}-1)\cdot 2.8019^w \Big\}.$$
  **Why this is dualizable (unlike raw `H(p) + ln E`!):** Dropping the non-convex `ln E` term via `ln E <= -n ln vartheta + n eta` turns the objective into **pure concave entropy $H(p)$** (Wait: minimizing a concave function is still non-convex, so lower-bound via the **strictly convex Rényi-2 proxy** $H(p) \ge -\ln\|p\|_2^2 = -\ln\big(7^{-n}(1 + \sum_\xi |\hat{p}(\xi)|^2)\big)$ — turning the problem into **maximizing the weighted $\ell_2$ norm $\sum_{\xi \in \Omega_n} |\hat{p}(\xi)|^2$ over the convex polytope $\Delta \cap \{\text{exact } B_0\text{-shell bounds}\}$**, OR lower-bounding $H(p)$ directly by the **exact `u_1`-face $\mathcal{P}_n$ distance** $\min_{p^* \in \mathcal{P}_n} \|p - p^*\|_1$ via Fannes–Audenaert / Pinsker!).
  Explicitly, if $d(p, \mathcal{P}_n) = \min_{p^* \in \mathcal{P}_n} \frac{1}{2}\|p - p^*\|_1 \le \delta_n(\eta)$ with $\delta_n(\eta) \to 0$, then Fannes–Audenaert gives $H(p) \ge H(p^*) - \delta_n n\ln 7 - h_2(\delta_n)$! Thus **proving a dual upper bound on $\delta_n(\eta)$ from the `B_0`-shell constraint + testing a certified `Phi_n^{\mathrm{spec}}(\eta)` lower bound via $\max \|p\|_2^2$ (non-DNN!)** attacks the **exact non-flat uncertainty principle on $\Omega_n = \mathbb{Z}_7^n \setminus B_0(n)$**!
- **Which closed Bucket(s) & hidden assumption(s) it breaks:** Breaks **Bucket 09** (forward hypercontractivity $T_\rho$ omits the exact `B_0`-shell constraint where $w < 0.7247 n$ modes vanish at $\eta = 0$), **Bucket 45 `SDPI`** (which tested the unconstrained channel on all of $\Delta$ rather than the `B_0`-shell-trapped set), and **`S31_1`** (which tested Borell–Lieb reverse hypercontractivity where flat mode $f = \mathbf{1}$ dominated). Note the crucial **honest warning** from `u1-renyi2-stability` §2: at $\eta = 0$, the **DNN/Shor quadratic lift** of $\max \|p\|_2^2$ already hits the trivial $\vartheta^{-n}$ at $n=1, 2$ — so the dual of $\max \|p\|_2^2$ **must** incorporate a non-DNN cut (such as **T2-2's `G_1, G_2` + `lam_row`**, or higher-degree **SOS** / exact **vertex-polytope $\ell_\infty$-free `H(p)`** via `R_\varphi`!).
- **Prior-art lookup citations:**
  - `atlas_query.py --search "hypercontractivity"` $\to$ Bucket 09 + `S1` (explicit cross-angle hook: Fourier uncertainty on $\ker(A_n)$).
  - `archive_search.py "reverse hypercontractivity OR Mossel OR Borell OR noise stability" --all` $\to$ 8 hits including `S31_1_NONCONIC_WRAP_DUALS.md` (flat-mode dominance kill) and `F21-C2`.
  - `archive_search.py "0.7247 OR 0.356896 OR B_0 shell OR Hamming weight B_0" --all` $\to$ 8 hits, **zero** hits on the `0.7247 n` `B_0`-shell trapping bound.
  - `archive_search.py "Donoho-Stark OR uncertainty principle OR Tao uncertainty" --all` $\to$ zero hits on a `B_0`-shell-conditioned $\mathbb{Z}_7^n$ uncertainty bound.
- **Calibration Quartet check:**
  - **`C_5` & keyed-flat $C_5^{\boxtimes 4}$ ($M=25$):** **PASS** (exact $5^m$ code laws lie in $\mathcal{P}_{2m}(C_5)$ with $\eta = 0$ and $H(p_C) = m\ln 5 = 2m\ln\vartheta(C_5)$, giving $\Phi_{2m}(\eta) = 0$ for all $\eta \ge 0$ — zero false gap on $C_5$!).
  - **`W32.3` / `P_6 = 3` / `H_8 = 3.301694`:** **N/A** as a standalone graph functional (implies $\Theta(C_7) \le \vartheta e^{-\eta}$ directly via `u1-renyi2-stability` §4).
  - **`G0` ghost/null separation:** Any positive-conflict ghost pays strictly positive $\eta$, separating $\eta = 0$ (`\mathcal{P}_n`) from random sets.
  - **`G_27` positive control:** $\Theta(G_{27}) \le 7 < 9 = \vartheta(G_{27})$ forces code laws to have $\eta \ge \ln(9/7) = 0.251314$; hence $\Phi_{G_{27}}(\eta) > 0$ holds for some $\eta \in (0, 0.251314)$ if and only if rate-level stability holds on $G_{27}$ (a superb finite sanity test for any proposed non-DNN dual!).
- **Exact smallest `< 30 s` falsifier:** First test the **exact LP distance** $d_1(\eta) = \max\{d(p, \mathcal{P}_2) : p \in \Delta(\mathbb{Z}_7^2),\; \sum_{B_0\setminus\{0\}} \frac{\lambda_\xi}{\lambda_0^2}|\hat{p}(\xi)|^2 \le e^{2\eta}-1\}$ at $n = 2$ (and $n=3$ for $\eta = 0.005, 0.01, 0.01787$) — AND test whether the `B_0`-shell constraint + T2-2's 3-point $(G_1, G_2, \lambda_{\mathrm{row}})$ dual certifies $\max \|p\|_2^2 < \vartheta^{-n}$ strictly at $n = 2, 3$ (beating the DNN/Shor tie at $\vartheta^{-n}$!). If `G_1, G_2, lam_row` still tie at $\vartheta^{-n}$ on $\mathcal{P}_2$ (`R_2` LP/SDP), we immediately know degree-2 and 3-color signed-$T$ both miss `R_n = 0.063173 < 0.090852 = vartheta^{-2}`, forcing degree-4 / true non-quadratic `R_\varphi`!

---

## Summary Table for Chair T3–T4 Handoff

| Mechanism | Target Seam | Broken Wall / Assumption | Primary Status | `< 30 s` Decisive Test |
|---|---|---|---|---|
| **T2-1** | `S1` | Bucket 45 (`R_J, R_2` collapse) + `R_\varphi`'s ordering / blind-$\alpha_i$ gaps | `conjecture` | Evaluate $R_{\mathrm{conv}\text{-}J}$ & stay/move–chiral split on Phase 27 `n=6 K*` and Phase 46 `n=12` swap witnesses |
| **T2-2** | `S1 × S2` | Upgrades T1-1/T1-2 after proving `Alpha-Audit`'s `s_d` fails **`lam_row`** & **`G_2`** (`M_b >= 0` proved all $d$) | `conjecture` | Solve `lam_row`-enforced $(M_a, G_1, G_2, B_0=0)$ at $d=3$ ($k=\vartheta^3$) + `exp206` on `Circ45/47` & $Q_H$ |
| **T2-3** | `S1` (`Phi(\eta)`) | Buckets 09, 45 `SDPI`, `S31_1` (conditions on exact `0.7247 n` `B_0`-shell trapping) | `conjecture` | Certify `Phi_n^{\mathrm{spec}}(\eta)` / $\max \|p\|_2^2 < \vartheta^{-n}$ via non-DNN 3-color dual at $n=2, 3$ (with $G_{27}$ control) |

### Corrections Passed Forward to Chairs T3 & T4 (for Convocation Sync)
1. **Chair T1 Headline #2 (`Alpha-Audit` vs. `exp206`):** Do **not** state that `Alpha-Audit`'s `0.591009 * vartheta(C_7)^d` lift bounds `exp206`'s active core $(Z_a, Y_1, \lambda_{\mathrm{sum}}, \lambda_{\mathrm{row}})$ — `s_d` violates `lam_row` (`[5.1976, 5.3680]` vs. `4.5052` at $d=2$) and `G_2` (`-3.55e-3` at $d=2$), while satisfying `M_b >= 0` for all $d \ge 1$ (proved above) and `G_3, G_4 > 0` at $d=2$.
2. **`SYNTHESIS_PLAYBOOK.md` L61 (from Chair T1):** Fix the reversed $Q_H$ implication ($\Theta(Q_H) < \vartheta(Q_H)$ does **not** imply $\Theta(C_7) < \vartheta(C_7)$).
3. **Bucket 49 README (from Chair T1):** Fix $\vartheta(C_7)^3 = 36.517283...$ (not `36.517347`).
4. **Track M naming collision (from Chair T2):** Distinguish `socratic_step19_blackboard/track_m/` (multi-frame unions `G_710/G_712`) from Seam `S6` mixed kernel $M_{d,k} = L_{u_1}^{\otimes(d-k)} \otimes Q_{C_7}^{\otimes k}$ (`CYCLE21_UR1PP_REPORT.md`).

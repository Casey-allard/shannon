# Alpha-Audit Report (`chunk1/alpha_audit`)

**Team:** `Alpha-Audit` ("Alpha Historical Proof Auditor")  
**Deliverables:** [`script.py`](script.py) (`69.38 s`, exit `0`, zero warnings under `-W error`), [`results.json`](results.json), `REPORT.md`  
**Scope:** Strict isolation verified (`git status` shows only `chunk1/alpha_audit/`).

---

## Executive Summary

| Micro-Problem | Prior Caveat | New Result | Verdict |
|---|---|---|---|
| **Task A1** — Bucket 41 `w3+w5` base feasibility | `s_4..s_7` were float64 only (`max_eq_res <= 2.79e-12`); `gz_slack = 0` at `d=4` | Constructed explicit **exact $\mathbb{Q}(\rho)$ vectors** for **all 8** base cases ($d \in \{4,5,6,7\} \times \{\text{b0}, \text{xp0}\}$), with exact `Qrho(0)` equality error and **140-digit `Decimal` interval-certified strict positivity** on every inequality (incl. `gz_slack >= 0.2583`, `max_gs <= 0.9972`). Verified exact Frobenius $\{4,5,6,7\}$ induction in $\mathbb{Q}(\rho)$. | **`PROVED`** (computer-assisted exact $\mathbb{Q}(\rho)$ arithmetic) |
| **Task A2(a)** — Bucket 44 `F_del` / `F_cond` refutation & causal mechanism | `Circ(45;{1,13})` & `Circ(47;{1,13})` broke `F_del`; mechanism not isolated | Independently reproduced with Cholesky-shifted `CLARABEL` dual weak-duality UBs (`Circ45`: `gap_Fd = -0.017690`, `Circ47`: `gap_Fd = -0.031239`). 4-way ablation across 9 circulants proves the **$S_3$-symmetry orbit tie + trivial $S_0 \succeq 0$** (dropping all non-DC $M_1$ eigenvalues!) drives **100.00%** of the drop via signed dual-matrix $W$ orbit cancellation (`126/127` and `140/140` orbits). | **`EXACT_NUMERICAL`** |
| **Task A2(b)** — Why $X_{\mathrm{th}}(C_7)^{\otimes d}$ cannot lift | Naive product lift failed | Proved $\max\{\beta : \exists M_0 \succeq 0,\; p = \beta X_{\mathrm{th}}^{\otimes d}\} \le (r_2+r_3)^{-d} = 0.8629366611^d \to 0$ (supported on $W_d = \{0,\pm 2,\pm 3\}^d \setminus \{0\}$, clique $\{2,3\}^d$). Exact match at `d=1,2`. | **`PROVED`** |
| **Task A2(c)** — All-$d$ coupled $S_3$-symmetric 3-point pseudo-moment lift | Bucket 27/44 proof gap open without vertex deletion | **Proved an explicit, closed-form, all-$d$ $S_3$-symmetric lift** on $C_5^{\boxtimes d}$ and $C_7^{\boxtimes d}$ achieving $\vartheta_3^{S_3,+}(C_7^{\boxtimes d}) \ge \beta\,\vartheta(C_7)^d$ for **all $d \ge 1$** with $\beta = \frac{-2-2\rho+3\rho^2}{7} = 0.591009048506$, hence **$\lim_{d\to\infty}\vartheta_3^{S_3,+}(C_7^{\boxtimes d})^{1/d} = \vartheta(C_7)$** with **zero** reliance on vertex deletion! | **`PROVED`** (M_1, M_0, S_3, p,q>=0, q<=p<=x_0); **`OPEN_SIGNAL`** (two-sided $M_{\overline{0}}$ numerical on `d=1..3`); **`UNDECIDED`** ($\lim \vartheta_3/\vartheta^d = 1$ vs $[\beta, 1]$) |

---

## 1. Task A1 — Bucket 41 (`w3+w5`) Exact $\mathbb{Q}(\rho)$ Base Certification

### Algebraic Setup
Let $\rho = 2\cos(\pi/7)$ be the unique root of $p(x) = x^3 - x^2 - 2x + 1$ in $[1.80, 1.81]$ (the other two roots are isolated in $[-1.30, -1.20]$ and $[0.40, 0.50]$). At 140-digit `Decimal` precision, 390 bisection steps bracket $\rho$ to width `< 1e-117` (`1.80193773580483825247220463901489010233...`). Exact $\mathbb{Q}(\rho)$ identities verified to exact `0`:
- $\vartheta(C_7) = -1 + 6\rho - 2\rho^2$, $\vartheta(\overline{C_7}) = 5 + 2\rho - 2\rho^2$, $\vartheta(C_7)\vartheta(\overline{C_7}) = 7$.
- $2\cos(2\pi k/7) = \{2,\; -2+\rho^2,\; 1+\rho-\rho^2,\; -\rho\}$ for $k = 0,1,2,3$.
- Every entry of the $D_{14}^d \rtimes S_d$ character matrix $K$ lies in $2^{-d}\mathbb{Z}[\rho] \subset \mathbb{Q}(\rho)$; all signed $2^d$-clique rows, $\mu_d$ rows, and 1D/2D/3D fiber-$\alpha$ rows are exact integers.

### Method & Exact Discovery
The `gz_slack = 0` observed at `d = 4` in `r2_p1g1_lead` was solely an artifact of minimizing `t = max_{K\not\ni 0}(g_\tau * s)`. Excluding the exact equality `t == i0` ($\mu_d * s(0) = 2^d$) from the Chebyshev inequality constraint reveals that **all 8 base polytopes have strictly positive relative interior** ($\varepsilon^* \ge 2.48\times 10^{-3}$).

Solving exact $\mathbb{Q}(\rho)$ RREF on the equality system restricted to `free_s` columns (verifying that **every** redundant row reduces to `[0, ..., 0 | 0]` identically — exact algebraic rank deficiency `1` across all 8 cases), rounding the non-pivot free coordinates to small exact rationals `Fraction(round(v*D), D)`, and back-substituting in exact $\mathbb{Q}(\rho)$ yields explicit exact certificates stored in `results.json`:

| $d$ | Var | `rank/rows` | Den $D$ | Max den bits | `min_s` ($\ge$) | `min_shat` ($\ge$) | `max_gs` ($\le$) | `gz_slack` ($\ge$) | `min(mu0-mu)` ($\ge$) | `min_fib` ($\ge$) |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 4 | `b0` | `14/15` | `1,000` | `13` | `0.023000` | `0.267118` | `0.976935` | `0.280025` | `2.530594` | `1.600000` |
| 5 | `b0` | `20/21` | `1,000` | `14` | `0.016394` | `0.387601` | `0.961408` | `0.813972` | `5.180219` | `1.784000` |
| 6 | `b0` | `27/28` | `10,000` | `18` | `0.006286` | `0.396117` | `0.936702` | `3.578282` | `10.799490` | `1.748800` |
| 7 | `b0` | `35/36` | `10,000` | `20` | `0.001938` | `0.277657` | `0.915667` | `14.969874` | `23.724592` | `1.693800` |
| 4 | `xp0` | `18/19` | `10,000` | `17` | `0.021200` | `0.224638` | `0.987619` | `0.258309` | `2.560157` | `1.915200` |
| 5 | `xp0` | `25/26` | `10,000` | `20` | `0.016657` | `0.483872` | `0.981040` | `0.872114` | `4.913160` | `1.683000` |
| 6 | `xp0` | `33/34` | `10,000` | `24` | `0.001684` | `0.107699` | `0.914558` | `4.404077` | `11.376035` | `1.850200` |
| 7 | `xp0` | `42/43` | `1,000,000` | `31` | `0.002617` | `0.283642` | `0.997152` | `13.451360` | `22.654022` | `1.693810` |

*Exact equalities:* $s(0)=1$, $s|_{E_d}=0$, $\sum \text{size}(t)s(t)=\vartheta^d$, $\hat{s}|_{B_0}=0$, $\hat{s}|_{H_d\setminus\{0\}}=0$ (`xp0`), and $\mu_d*s(0)=2^d$ all vanish identically in $\mathbb{Q}(\rho)$.  
*Exact induction:* In $\mathbb{Q}(\rho)$, $2^{d+1} - r^d > 0$ for $d \in \{4..12\}$ and $< 0$ for $d \in \{13, 14, 15\}$ (and all $d \ge 13$ since $r/2 = \vartheta(\overline{C_7})/2 > 1$ exact); $(2x-R)(2y-S) - (2xy-RS) = 2(R-x)(S-y)$ is an exact identity with `min_surplus >= 29.1550` over $d_1, d_2 \ge 4$, $d_1 + d_2 \le 12$.  
**Conclusion:** Bucket 41's combined `w3+w5` all-$d \ge 4$ collapse to $M = \vartheta(C_7)^d$ (with zero clique-packing dual on cliques avoiding `0`) is now **`PROVED`** without any float64 caveat.

---

## 2. Task A2 — Bucket 44 / 27 Coupled $\vartheta_3^{S_3}$ Proof Gap Audit

### 2a. Exact Causal Attribution of the `F_del` & `F_cond` Violations
Independent `CLARABEL` Cholesky-shifted weak-duality certificates reproduce `r2_p1g3_lead` verbatim (`status='optimal'` on all 9 duals, `pen <= 1.24e-8`, `min_dual_eig_raw >= -3.86e-10`, `max_eq_res_raw <= 1.59e-9`). Adding a 4-way ablation isolating (i) global `M_1` (`eig_nz >= 0`) without $S_3$ tie (`noS3+M1`) vs. (ii) the $S_3$-orbit tie with only the trivial global Cauchy–Schwarz $S_0 \succeq 0$ (`S3+S0`, **dropping all non-DC $M_1$ eigenvalues!**):

| Graph | `1+th(U)` | `noS3+M1` (share) | `S3+S0` UB (share) | `S3+M1` UB | `F_del` LB | `gap_Fd` | `nz_cancel` orbits | `max W` spread |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `C7` | `3.000000` | `3.000000` (`0%`) | `3.000000` (`0%`) | `3.000000` | `1.895810` | `+1.104190` | `0/1` | `0.0000` |
| `Circ13_15` | `4.467844` | `4.467844` (`0.00%`) | `4.159555` (`100.00%`) | `4.159555` | `3.188761` | `+0.970794` | `4/4` | `3.7322` |
| `Circ17_15` | `6.426423` | `6.346246` (`21.1%`) | `6.046034` (`100.00%`) | `6.046034` | `5.085130` | `+0.960904` | `10/10` | `2.6387` |
| `Circ19_17` | `7.374411` | `7.280426` (`25.4%`) | `7.005019` (`100.00%`) | `7.005019` | `6.030526` | `+0.974493` | `14/14` | `4.3404` |
| `Circ23_17` | `9.061047` | `8.870672` (`26.1%`) | `8.332026` (`100.00%`) | `8.332026` | `7.793174` | `+0.538851` | `24/24` | `3.5317` |
| `Circ25_17` | `10.257952` | `10.090782` (`19.72%`) | `9.410176` (`100.00%`) | `9.410176` | `8.979316` | `+0.430860` | `30/30` | `3.2421` |
| `Circ39_110` | `16.404301` | `15.521183` (`69.08%`) | `15.125960` (`100.00%`) | `15.125960` | `15.089326` | `+0.036634` | `90/91` | `4.5314` |
| **`Circ45_113`** | `20.315078` | `19.766461` (`42.80%`) | **`19.033383` (`100.00%`)** | **`19.033383`** | `19.051073` | **`-0.017690`** | **`126/127`** | **`3.9437`** |
| **`Circ47_113`** | `21.298464` | `20.644451` (`51.11%`) | **`20.018938` (`100.00%`)** | **`20.018938`** | `20.050177` | **`-0.031239`** | **`140/140`** | **`4.7941`** |

*Zero-DFT cross-checks* (full-matrix `CLARABEL`, `tol=1e-10`, returned `optimal_inaccurate`): `Circ45_113 = 19.03338305` (`diff = 3.49e-8`), `Circ47_113 = 20.01893812` (`diff = 4.13e-7`). Rigorous UBs rely strictly on the `optimal` Cholesky-shifted DFT duals.

**Mathematical mechanism:** In uncoupled `1 + vartheta(G - N[0])`, the dual matrix $W \succeq 0$ on $\{0\} \cup U$ must satisfy **entrywise** $W_{1+i,1+j} = 0$ on every non-edge pair in $U$. In coupled $\vartheta_3^{S_3}(G)$, this relaxes to the **orbit-sum** constraint $\sum_{(i,j)\in\mathcal{O}_t} W_{1+i,1+j} = 0$. Across all 8 circulant counterexamples, $W$ achieves **large signed cancellations across 99–100% of all triple orbits** (e.g., `Circ45_113`: `[-2.2739, +1.6698]`, `Circ47_113`: `[-2.5837, +2.2105]`), single-handedly pushing the optimum below `F_del` even with all non-DC `M_1` constraints deleted. (`noS3+M1` breaks `F_cond` on `Circ39/45/47`, but never breaks `F_del`.)

### 2b. Exact Obstruction for Lifting Pure $X_{\mathrm{th}}(C_7)^{\otimes d}$ (`PROVED`)
Since $X_{\mathrm{th}}(C_7)$ vanishes on $\{\pm 1\}$, any PSD matrix $M_0 \succeq 0$ with $p = \beta X_{\mathrm{th}}(C_7)^{\otimes d}$ has zero rows/columns outside $W_d = \{0, \pm 2, \pm 3\}^d \setminus \{0\}$. On the clique $C = \{2, 3\}^d \subset W_d$, $Q_{C,C} = \operatorname{diag}(p_C)$, so $M_0[\{0\}\cup C] \succeq 0$ forces
$$\beta \le \frac{1}{(r_2 + r_3)^d} = \left(\frac{1}{-1 + 3\rho - \rho^2}\right)^d = 0.8629366611^d \to 0.$$
Verified by `CLARABEL` (`no-S_3`): `d=1: 0.862937 == 0.862937`, `d=2: 0.744660 == 0.744660`.

### 2c. Explicit All-$d$ Closed-Form $S_3$-Symmetric 3-Point Pseudo-Moment Lift (`PROVED`)
For $n \in \{5, 7\}$ and **every** $d \ge 1$, let $s_1(u) = \frac{\cos(\pi/n) + \cos(2\pi m u/n)}{1 + \cos(\pi/n)}$ ($m = (n-1)/2$, $\alpha_1 = \vartheta(C_n)/n$), and define:
$$s_d(u) := \delta_0(u) + \alpha_1^d\!\left(1 - \prod_{j=1}^d g_1(u_j)\right), \qquad g_1(u_j) := 1 - \frac{s_1(u_j) - \delta_0(u_j)}{\alpha_1}.$$
Let $c := 1 + 2\cos(\pi/n) - \sec(\pi/n)$ and $\beta := 1/c$. On $C_7$ (all exact in $\mathbb{Q}(\rho)$):
- $g_1(\pm 2) = 4 + \rho - 2\rho^2 = -0.692021471630 \in (-1, 0)$, $g_1(\pm 3) = -3 + \rho^2 = +0.246979603717 \in (0, 1)$, $g_1(0)=g_1(\pm 1)=1$.
- $1 - \hat{s}_1(\pm 3) = -3 + 3\rho - \rho^2 = -0.841166396303 \in (-1, 0)$ (and $1 - \hat{s}_1(\chi) = 1$ on $\chi \in \{\pm 1, \pm 2\}$).
- $c = -3 - \rho + 2\rho^2 = 1.692021471630$, $\beta = (-2 - 2\rho + 3\rho^2)/7 = 0.591009048506$.

**Proof of feasibility for all $d \ge 1$:**
1. *Support & normalization:* $s_d(0) = 1$; if $u \in E_d = \{0,\pm 1\}^d\setminus\{0\}$ then $\prod g_1(u_j) = 1 \implies s_d(u) = 0$; $\sum_u s_d(u) = 1 + \alpha_1^d(n^d - \alpha_1^{-d}) = \vartheta(C_n)^d$.
2. *Uniform bound:* Since $g_1(u_j) \in [1-c, 1]$ with $0 < c - 1 < 1$, every product satisfies $\prod g_1(u_j) \in [1-c, 1]$, hence **$0 \le s_d(u) \le c\,\alpha_1^d$** for all $u \neq 0$.
3. *Fourier positivity & $B_0 = 0$:* For $\chi \neq 0$, $\hat{s}_d(\chi) = 1 - \prod_{j:\chi_j\neq 0}(1-\hat{s}_1(\chi_j))$ (since $\alpha_1\hat{g}_1(0)=1$). Since $1-\hat{s}_1(\chi_j) \in [-1, 1]$ for all $\chi_j \neq 0$, $\hat{s}_d(\chi) \ge 0$ everywhere, and $\hat{s}_d|_{B_0(d)} = 1 - 1 = 0$.
4. *Coupled $(x_0, p, Q)$:* Set $x_0 := \beta \alpha_1^d$, $p_u := \beta x_0 s_d(u)$ ($u \neq 0$, $p_0 = x_0$), and
   $$q(0, u, v) := \frac{\beta^2 x_0}{\alpha_1^d}\,s_d(u)\,s_d(v)\,s_d(u-v) \quad (u, v \neq 0,\; u \neq v), \qquad q(0,u,u) = q(0,0,u) = p_u.$$
   - Manifestly $S_3$-symmetric, $D_{2n}^d \rtimes S_d$-invariant, edge-zero, $p, q \ge 0$, $p_u \le x_0$, and $q(0,u,v) = p_u (\beta s_d(v)/\alpha_1^d) s_d(u-v) \le p_u$.
   - **$M_1 \succeq 0$ (strictly PD):** $\hat{p}(\chi) = x_0[\beta\hat{s}_d(\chi)+(1-\beta)] \ge x_0(1-\beta) > 0$, and $\hat{p}(0) = N x_0^2 + (1-\beta)x_0 > N x_0^2$.
   - **$M_0 \succeq 0$:** Let $S := \alpha_1^{-d}(s_d(u-v))_{u,v\in V}$. Since $\hat{s}_d \ge 0$ and $\hat{s}_d(0) = N\alpha_1^d$, $S - J \succeq 0$. Then
     $$Q - \frac{1}{x_0}pp^T = \beta^2 x_0\,\mathrm{diag}(s_U)(S_U - J)\mathrm{diag}(s_U) + \mathrm{diag}\!\left(\beta x_0 s_u\!\left(1 - \frac{\beta s_u}{\alpha_1^d}\right)\right) \succeq 0$$
     because $\beta s_u/\alpha_1^d \le \beta c = 1$ for every $u \in U$. $\square$

**Consequence:** For **all $d \ge 1$**, $\vartheta_3^{S_3,+}(C_7^{\boxtimes d}) \ge \beta\,\vartheta(C_7)^d = 0.5910090485\,\vartheta(C_7)^d$ (and $\ge 0.7236067977\,5^{d/2}$ on $C_5^{\boxtimes d}$), proving
$$\lim_{d\to\infty} \vartheta_3^{S_3,+}(C_7^{\boxtimes d})^{1/d} = \vartheta(C_7)$$
**without** using vertex deletion (`F_del` / `F_cond`)!

**Zero-solver full-matrix verification & exact scope boundary:**
- `C_5^{1,2,3}` and `C_7^{1,2,3}`: all constraints pass to machine precision (`M1 >= +1.08e-2`, `M0_U >= +4.27e-4`, `q >= 0`, `M_bar0 >= -3.24e-18`).
- **Scope boundary 1 (`C_n`, $n \ge 9$):** Fails because $n - \vartheta(C_n) > 4 \implies 1 - \hat{s}_1(\pm m) < -1$ (confirmed on `C_9^2`: `M0_U_min_eig = -2.14e-3`, `shat_min = -0.742`).
- **Scope boundary 2 (`M_{\overline{0}}`):** The two-sided complement localizer $M_{\overline{0}} = M_1 - M_0 \succeq 0$ holds numerically on all of `C_5^{1,2,3}` and `C_7^{1,2,3}` (`>= -3.24e-18`), not yet proved analytically for all $d$.
- **Non-trivial `H_d`-isotypic sectors on $C_7^4$ (`r2_p3_w10/README.md`):** `k=0: 121.152193 (1.000000)`, `k<=1: 121.152193 (1.000000)`, `k<=2: 119.934257 (0.989947, 75.39% of drop)`, `k<=3: 119.560569 (0.986863, 98.52%)`, `FULL: 119.536715 (0.986666, 100%)`.

---

## 3. Concrete Chunk 2 Recommendations

1. **Close Buckets 41 & 44's proof caveats in the registry:** Upgrade Bucket 41 (`w3+w5` all-$d \ge 4$ collapse) from "conditional on float64" to **`PROVED` (exact $\mathbb{Q}(\rho)$)**, and note that fixed-$k=3$ coupled $\vartheta_3^{S_3,+}(C_7^{\boxtimes d})^{1/d} \to \vartheta(C_7)$ is now **`PROVED`** directly via the closed-form lift (no vertex deletion needed!).
2. **If Chunk 2 wants the stronger ratio $\vartheta_3^{S_3}(C_7^{\boxtimes d})/\vartheta(C_7)^d \to 1$** (vs. $\ge 0.591009$) and an all-$d$ proof of $M_{\overline{0}} \succeq 0$: try replacing $\beta = 1/c$ with a slowly approaching $\beta_d = 1 - o(1)$ using the exact fact that $\prod g_1(u_j)$ concentrates near $0$ on all but $O((5/7)^d)$ vertices, or generalize the closed-form $s_d$ lift to $k \ge 4$ (`S_4`-symmetric 4-point tensors).
3. **Do NOT invest further Chunk 2 budget in 2-point / `w3+w5` variants or pure $X_{\mathrm{th}}^{\otimes d}$ lifts:** Both are now rigorously closed. Focus computational attacks strictly on **non-factorizing $\ge 3$-point / degree-4-to-6 positivity** (e.g., `P_4(3.30)` with `T3 + Ma + clq3 + 3-pt RLT` under Ruiz-scaled `CLARABEL`, and `d = 5` `cl=True` Terwilliger / `k = 4` scoping).

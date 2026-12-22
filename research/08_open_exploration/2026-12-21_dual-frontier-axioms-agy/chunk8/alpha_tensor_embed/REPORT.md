# Team `Alpha-Tensor-Embed-Scaling` — Chunk 8 Report

**Directory:** `research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk8/alpha_tensor_embed/`  
**Deliverables:**
- [`script.py`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk8/alpha_tensor_embed/script.py) — clean, self-contained, `-B -W error` zero-warning execution (`35.467 s`, exit `0`, zero `__pycache__`)
- [`results.json`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk8/alpha_tensor_embed/results.json)
- `REPORT.md`

---

## Executive Summary

**Bottom line on the Chunk 8 question:** Does Chunk 7's $G_{N[0]}$ Tensor-Embedding Theorem yield a genuine all-$d$ $\Theta(C_7)$ inequality beyond the `q_k` ansatz?

- **As a refutation of the `s_d` / `q_k` ansatz (`PROVED`):** **YES** — we prove (i) the exact spectrum theorem for $G_{C_n}$, (ii) an **exact Two-Sided Pinning Theorem** proving $\lim_{m\to\infty}(\lim_{d\to\infty}\beta_m^{*,\text{Schur}})^{1/m} = c^{-1}$ on both $C_5$ and $C_7$, (iii) a new **all-$d \ge 3$ refutation of `q_4` at $m = 6$ on $C_7$** ($\beta_6^* \le 0.323870 < 0.349292 = c^{-2}$), (iv) a tightened **$\beta_4^*(C_7^{d\ge 4}) \le 0.584680$** via an entangled antisymmetric mode (pure homogeneous $w_0 = 0$), and (v) an exact **growing-$m = \gamma d$ refutation of `s_d(\rho)`** forcing $\rho \le \vartheta c^{-\gamma}$ for every $\gamma > 0$.
- **As a standalone $\Theta(C_7) < \vartheta(C_7)$ cap beyond `q_k` (`REFUTED` / `NO`):** **NO** — every mechanism is symmetric between $C_5$ and $C_7$ (in particular, growing $m = \gamma d$ kills `s_d(\sqrt{5})` on $C_5$ identically!). On real codes, the dual inequality $\langle M^{(d)}, \tilde w \tilde w^T \rangle \ge 0$ is a valid degree-4 SoS inequality ($\ge 0$ everywhere), **passes all real `C_5` optimal codes trivially with `hits = 0`** (because $C_5^{2k}$ codes put zero mass on `dist_type (0^{d-2}, 2, 2)` and support mass only on coordinates where $s_d = 0$!), and cannot cap $\rho < \vartheta(C_7)$ without an external lower bound forcing $\mathbb{E}[x_{\tilde A}] > 0$ and $p \approx s_d$.

| Result | Key Quantitative Output | Tag |
|---|---|---|
| **1. Exact $G_{C_n}$ Spectrum Theorem** | $G_{C_n} = \alpha_1^{-1} I - \sec(\pi/n)\, W W^T$; mult$(\alpha_1^{-1}) = |S|-2$ for **all** $\|S\| \ge 3$; spectral radius $= \alpha_1^{-1}$ for $C_5, C_7$ (fails on $C_9$: `-1.3200`). | **`PROVED`** |
| **2. Non-$N[0]$ separable `ker(W_S^T)` lifts** | `N[0]` strictly beats `P_3`, `V\{0}`, `V(C_n)` on all 3 tested cases (`C_5^2`, `C_7^2`, `C_7^3`). | **`EXACT_NUMERICAL` / `REFUTED`** |
| **3. $\beta_4^*(C_7^{d\ge 4})$ tightened via entangled mode** | `0.587046` ($d=3$) $\to$ **`0.584680`** ($d=4, 5$; lift diff `1.55e-15`), `w0 = 0` identically; `sin_3` leakage `17.81%` at $d=3$. | **`PROVED`** |
| **4. New `q_4` killer at $m = 6$ (all $d \ge 3$)** | `C_7^3` symmetric 4-IS: **`beta_6^* <= 0.323870 < 0.349292 = c^{-2}`**. `C_5^3`: **`0.477659 < 0.523607`**. | **`PROVED`** |
| **5. Exact Two-Sided Pinning Theorem ($n \in \{5, 7\}$)** | $c^{-(m-2)} \le \beta_m^{*,\text{Schur}} \le \alpha_1^{-(\lceil\log_2(m-2)\rceil+1)} c^{-(m-2)}$ for all $d \ge \lceil\log_2(m-2)\rceil+1$. Exact asymptotic base $c^{-1}$. | **`PROVED`** |
| **6. Dual SoS calibration on real codes** | Valid ($\ge 0$) on all 6 real witnesses (`C_5^2` M=5, `C_5^4` KF M=25, `C_5^4` RG M=16, `C_7^3` M=33, `C_7^4` M=108, `C_7^5` M=367). `C_7^{3,4}` duals have **`w0 = 0` identically**. | **`PROVED` / `EXACT_NUMERICAL`** |
| **7. Growing $m = \gamma d$ theorem on `s_d(\rho)`** | Forces $\rho \le \vartheta c^{-\gamma} < \vartheta$ for every $\gamma > 0$ on **both $C_5$ and $C_7$** (null-separation!). **Exact cancellation** on damped `q_m`: $\beta_m \alpha_1^{d_0} c^{m-2} = \alpha_1^{d_0} \ll 1$. | **`PROVED`** |
| **8. Does tensor-embed cap $\rho < \vartheta(C_7)$ alone?** | Symmetric with $C_5$; optimal $C_5^{2k}$ codes evade `(0^{d-2},2,2)` completely (`s_2(1,2)=0` vs `p_real(1,2)=0.2`). | **`REFUTED` (`NO`)** |

---

## Part A: $\beta_m^*$ Scaling, Exact $G_{C_n}$ Spectrum, & Two-Sided Pinning Theorem

### A1. Exact $\beta_m^*(C_n^{\boxtimes d})$ Bounds ($m = 3, 4, 5, 6$)

For any independent set $A$ of size $r = m - 2$ containing $0$, $L(x_A) \succeq 0$ for `q_m(\beta)` is equivalent to $\beta \le 1 / \lambda_{\max}(H_A)$ where $H_A = \alpha_1^d F_A^{1/2} G_{W_A} F_A^{1/2}$. By `G_{N[0]}` tensor embedding, every upper bound at $d_0$ holds for **all $d \ge d_0$** (and holds for $m = 3$ as well since $N[0] \times W_{\{0\}} \subset W_{\{0\}}$).

Constants:
- $C_5$: $\vartheta = 2.236068$, $\alpha_1 = 0.447214$, $c = 1.381966$, $c^{-1} = 0.723607$, $c^{-2} = 0.523607$, $c^{-3} = 0.378885$, $c^{-4} = 0.274164$.
- $C_7$: $\vartheta = 3.317667$, $\alpha_1 = 0.473952$, $c = 1.692021$, $c^{-1} = 0.591009$, $c^{-2} = 0.349292$, $c^{-3} = 0.206435$, $c^{-4} = 0.122005$.

| Graph | $d$ | $\beta_3^*$ UB ($m=3$) | $\beta_3^*/c^{-1}$ | Best $A\setminus\{0\}$ ($m=4$, orbits) | $\beta_4^*$ UB ($m=4$) | $\beta_4^*/c^{-1}$ | $\beta_4^*/c^{-2}$ |
|---|---:|---:|---:|---|---:|---:|---:|
| $C_5$ | 1 | `0.809017` ($=\cos\frac{\pi}{5}$) | `1.1180` | — (1) | — | — | — |
| $C_5$ | 2 | `0.809017` | `1.1180` | `(2,2)` (3) | **`0.643427`** | **`0.8892`** | `1.2288` |
| $C_5$ | 3 | `0.809017` | `1.1180` | `(0,2,2)` (6) | `0.643427` | `0.8892` | `1.2288` |
| $C_5$ | 4 | `0.809017` | `1.1180` | `(0,0,2,2)` (10) | `0.643427` | `0.8892` | `1.2288` |
| $C_7$ | 1 | `0.796069` | `1.3470` | `(3)` (2) | `0.736976` | `1.2470` | `2.1099` |
| $C_7$ | 2 | `0.777934` | `1.3163` | `(0,3)` (7) | `0.610017` | `1.0322` | `1.7464` |
| $C_7$ | 3 | `0.773291` | `1.3084` | `(0,3,3)` (16) | `0.587046` | `0.9933` | `1.6807` |
| $C_7$ | 4 | `0.773291` | `1.3084` | `(0,0,3,3)` (30) | **`0.584680`** | **`0.9893`** | `1.6739` |

- **Exact closed form on $C_5$ (`PROVED`):** $\beta_3^*(C_5^d) \le \cos(\pi/5) = \phi/2 = 0.809016994...$ (`err = 6.66e-16` across $d = 1..4$).
- **Strict tightening on $C_7^4$ (`PROVED`):** For $A = \{(0,0,0,0), (0,0,3,3)\}$, the top eigenvector is strictly antisymmetric in **both** coordinates 0 and 1 (`sym_norm <= 7.16e-13`), with `67.00%` of its weight inside $N[0] \times N[0]$ and `33.00%` outside (exploiting $g_1(2) = -0.692021 < 0$). This lowers $\beta_4^*$ from Chunk 7's `0.587046` ($d=3$) to **`0.584680`** ($d=4$), verified at $d = 5$ (`|W| = 16321`, `eigsh = 1.7103365150084475`, exact $N[0]$-lift `1.7103365150084473`, diff **`1.55e-15`**).
- **Higher levels $m = 5, 6$:**

| Graph | $m$ | Scope | Best $A$ | $\beta_m^*$ UB | $\beta_m^*/c^{-(m-3)}$ | $\beta_m^*/c^{-(m-2)}$ | Kills $q_{m-2}$ / $q_{m-1}$? |
|---|---:|---|---|---:|---:|---:|---|
| $C_5^2$ | 5 | all 11 orbits | `(0,0),(0,2),(2,3)` | `0.585410` | `1.1180` | `1.5451` | no |
| $C_5^3$ | 5 | all 100 orbits | `(0,0,0),(0,2,2),(2,0,2)` | **`0.511457`** | **`0.9768`** | `1.3499` | kills `q_4_ext` (all $d \ge 3$) |
| $C_7^2$ | 5 | all 89 orbits | `(0,0),(0,3),(3,4)` | `0.485363` | `1.3896` | `2.3512` | no |
| $C_7^3$ | 5 | 662 triples (8 seeds) | `(0,0,0),(0,3,3),(3,0,3)` | `0.452519` | `1.2955` | `2.1921` | no (`q_4_ext` open at $m=5$) |
| $C_5^3$ | 6 | symmetric 4-IS | `(0,0,0),(0,2,2),(2,0,2),(2,2,0)` | **`0.477659`** | `0.9122` vs $c^{-2}$ | `1.7422` | kills `q_4` (all $d \ge 3$) |
| $C_7^3$ | 6 | symmetric 4-IS | `(0,0,0),(0,3,3),(3,0,3),(3,3,0)` | **`0.323870`** | **`0.9272`** vs $c^{-2}$ | `2.6546` | **kills `q_4` (all $d \ge 3$)** |

**Key observation:** Across $m = 3, 4, 5, 6$, $\beta_m^* / c^{-(m-2)}$ is strictly $> 1$ and **growing** (`1.12 -> 1.23 -> 1.35 -> 1.74` on $C_5$; `1.31 -> 1.67 -> 2.19 -> 2.65` on $C_7$). The Two-Sided Pinning Theorem below proves why $\beta_m^*$ can *never* fall below $c^{-(m-2)}$.

### A2. Exact $G_{C_n}$ Spectrum & Multi-Subgraph Theorem (`PROVED`)

For every odd $n \ge 5$, setting $m_f = (n-1)/2$ and $W_a = \big(\cos(2\pi m_f a/n), \sin(2\pi m_f a/n)\big)^T \in \mathbb{R}^2$,
$$G_{C_n} = \alpha_1^{-1} I - \frac{1}{\cos(\pi/n)}\, W W^T$$
(verified to `6.11e-16` on $C_5$, `3.66e-15` on $C_7$, `2.55e-15` on $C_9$). Consequences:
1. $G_{C_n}$ has only two eigenvalues: $\alpha_1^{-1}$ (multiplicity $n - 2$) and $\alpha_1^{-1}(1 - \frac{\vartheta}{2\cos(\pi/n)})$ (multiplicity $2$).
   - **$C_5$:** $\alpha_1 \lambda_{\min} = \mathbf{-0.381966}$ ($|\cdot| < 1 \implies \rho(G_{C_5}) = \alpha_1^{-1}$).
   - **$C_7$:** $\alpha_1 \lambda_{\min} = \mathbf{-0.841166}$ ($|\cdot| < 1 \implies \rho(G_{C_7}) = \alpha_1^{-1}$).
   - **$C_9$:** $\alpha_1 \lambda_{\min} = \mathbf{-1.319955}$ ($|\cdot| > 1 \implies \rho(G_{C_9}) > \alpha_1^{-1}$ — **phase transition between $C_7$ and $C_9$!**).
2. By Cauchy interlacing, **no** induced subgraph $S \subset C_n$ has $\lambda_{\max}(G_S) > \alpha_1^{-1}$, and **every** subset $S$ with $|S| \ge 3$ achieves $\lambda_{\max}(G_S) = \alpha_1^{-1}$ with exact multiplicity $|S| - 2$ (eigenspace $\ker(W_S^T)$). Verified across 9 subgraphs on $C_5$ and 10 on $C_7, C_9$ (`pair_{0,1}`, `pair_{0,2}`, `pair_{0,3}`, `N[0]`, `P_3`, `ind3={0,2,4}`, `N_2[0]`, `V\N[0]`, `V\{0}`, `V(C_n)`).
3. **Why `N[0]` beats all other separable `ker(W_S^T)` lifts (`EXACT_NUMERICAL`):** For $e \in \ker(W_S^T)$, the lifted Schur condition reduces to $\beta \le 1 / \lambda_{\max}(\alpha_1^{d_0} D_S^{-1/2} G_{W_A} D_S^{-1/2})$ where $(D_S)_{v'} = \sum_{u \in S} e_u^2 / f_{(u,v')}$. On all three benchmarks, `N[0]` strictly dominates `P_3`, `V\{0}`, and `V(C_n)`:
   - `C_5^2 A=(2,2)`: `N[0]` `0.6434` vs `V(C_5)` `0.6507`, `P_3` `0.8689`, `V\{0}` `0.9316`.
   - `C_7^2 A=(3,3)`: `N[0]` `0.6133` vs `V(C_7)` `0.6900`, `V\{0}` `0.6976`, `P_3` `0.9767`.
   - `C_7^3 A=(0,3,3)`: `N[0]` `0.5870` vs `V(C_7)` `0.6580`, `V\{0}` `0.6649`, `P_3` `0.9272`.
   *(Why $C_7^4$ still beat $C_7^3$ (`0.584680 < 0.587046`): the winning antisymmetric mode on coordinate 0 is **non-separable** and leaks `17.81%` energy into $\sin(6\pi u/7)$, trading a small eigenvalue loss on $G_1$ to boost $f_v$ at $u = \pm 2$ where $g_1(2) = -0.692021 < 0$.)*

### A3. Exact Two-Sided Pinning Theorem (`PROVED`, $n \in \{5, 7\}$)

**Theorem (Exact Asymptotic Rate of $\beta_m^{*,\text{Schur}}$):** For $n \in \{5, 7\}$, every $m \ge 3$ ($r = m - 2$), and every $d \ge d_0(r) := \lceil \log_2 r \rceil + 1$:
$$c^{-(m-2)} \;\le\; \beta_m^{*,\text{Schur}}(C_n^{\boxtimes d}) \;\le\; \alpha_1^{-(\lceil \log_2(m-2) \rceil + 1)} \, c^{-(m-2)}.$$
*Proof:*
- **Lower bound (all $d \ge 1$):** Since $g_1(u) \in [1-c, 1]$ and $|1-c| < 1$ on $C_5, C_7$, every product $g_d(u) = \prod g_1(u_j)$ lies in $[1-c, 1]$, so $0 \le \tilde s_d(v-a) \le c$ and $f_v \le c^r$. Since $\alpha_1 |\lambda_{\min}(G_{C_n})| < 1$, we have $\alpha_1^d G_d \preceq I$, hence $H_A = F_A^{1/2}(\alpha_1^d G_{W_A}) F_A^{1/2} \preceq F_A \preceq c^r I$, giving $\beta_m^{*,\text{Schur}} \ge c^{-r}$.
- **Upper bound ($d \ge d_0(r)$):** Choose any $r$-element subset $A_0 \subset \{0, 2\}^{d_0 - 1} \times \{3\}$ (a strict IS since $|2 - 0| = 2$) and $v_0 = (1, \dots, 1) \in W_{A_0}$ (since $|1 - 3| = 2$). For every $a \in A_0$, $v_0 - a \in \{\pm 1\}^{d_0-1} \times \{-2\}$, so $g_{d_0}(v_0 - a) = 1 - c$ and $f_{v_0} = c^r$. Lifting $\tilde A = \{0\}^{d-d_0} \times A_0$ with $w = e^{\otimes(d-d_0)} \otimes \delta_{v_0}$ gives $(H_{\tilde A})_{\text{RQ}} = \alpha_1^{d_0} c^r$, hence $\beta_m^{*,\text{Schur}} \le \alpha_1^{-d_0} c^{-r}$. $\square$

Taking $m$-th roots yields the exact limit $\lim_{m\to\infty}(\lim_{d\to\infty} \beta_m^{*,\text{Schur}}(C_n^{\boxtimes d}))^{1/m} = c^{-1}$ (`0.723607` on $C_5$, `0.591009` on $C_7$). *(On $C_7$ this diagonal bound alone already drops below $1$ at $m = 8, d_0 = 4$: $\beta_8^* \le 0.844551$; on $C_5$ at $m = 18, d_0 = 5$: $\beta_{18}^* \le 0.315840$.)*

---

## Part B: Real-Code & $C_5$ Calibration of the Dual SoS Inequality

Setting $\tilde w = (w_0, e^{\otimes(d-d_0)} \otimes z)$ on $L(x_{\tilde A})$ yields the **exact Sum-of-Squares inequality**
$$\langle M^{(d)}, \tilde w \tilde w^T \rangle = \mathbb{E}\!\left[x_{\tilde A} \left(w_0 + \sum_{v \in N[0]^{d-d_0} \times W_A} \big(e^{\otimes(d-d_0)} \otimes z\big)_v \, x_v\right)^{\!2}\right] \ge 0,$$
valid for **every** real independent-set distribution $\mu$ (and shift/$\operatorname{Aut}(C_n^d)$-average of any single independent set).

**Remarkable $C_7$ simplification (`PROVED`):** Because $z$ is strictly antisymmetric in coordinate 0 on $C_7^3$ ($A=(0,3,3)$) and coordinates 0, 1 on $C_7^4$ ($A=(0,0,3,3)$), we have $w_0^{\text{q}} = -\beta \alpha_1^d (\sum e_a)^{d-d_0} (z \cdot f_v) = \mathbf{0}$ identically (`|w0_d0| <= 9.5e-16`!) for **all $d \ge d_0$**. Thus the $C_7$ dual witness is **purely homogeneous** in degree-4 moments.

### B1. Evaluation on 6 Real Zero-Conflict Witnesses ($\operatorname{Aut}(C_n^d)$-Averaged)

| Witness | Dual Family | Active / Total Orients | Total Hits | `avg_E_fixed` | `avg_E_opt` | Cond. Var Range (active) | Valid ($\ge 0$) |
|---|---|---:|---:|---:|---:|---|---|
| `C5_d2_opt_M5` | `C_5^2 -> d`, `A=(2,2)` | `0 / 4` | `0` | **`0.0`** | `0.0` | — | `True` |
| `C5_d4_kf_M25` | `C_5^2 -> d`, `A=(0,0,2,2)` | `0 / 24` | `0` | **`0.0`** | `0.0` | — | `True` |
| `C5_d4_rand_greedy_M16` | `C_5^2 -> d`, `A=(0,0,2,2)` | `10 / 24` | `12` | **`+2.59e-5`** | `+1.49e-35` | `[0.0, 5.59e-32]` | `True` |
| `C7_d3_M33` | `C_7^3 -> d`, `A=(0,3,3)` | `12 / 12` | `96` | **`+1.98e-3`** | `+1.98e-3` | `[0.0847, 0.0853]` | `True` |
| `C7_d4_M108` | `C_7^3 -> d`, `A=(0,0,3,3)` | `10 / 24` | `72` | **`+1.67e-5`** | `+1.23e-5` | `[0.00172, 0.01960]` | `True` |
| `C7_d5_M367` | `C_7^3 -> d`, `A=(0,0,0,3,3)` | `12 / 40` | `26` | **`+1.70e-7`** | `+1.22e-7` | `[0.0, 0.00877]` | `True` |
| `C7_d4_M108` | `C_7^4 -> d`, `A=(0,0,3,3)` | `10 / 24` | `72` | **`+5.92e-5`** | `+2.56e-5` | `[0.00381, 0.03383]` | `True` |

### B2. Evaluation on Pseudo-Moments (`schur_norm` = invariant for all $d \ge d_0$)

| Family | `s_d` ($\beta=1$, opt $w_0$) | `q_3_ext` ($\beta=c^{-1}$) | `q_4` ($\beta=c^{-2}$) | Note on fixed $w_0^{\text{q}_3}$ |
|---|---:|---:|---:|---|
| `C_5^2 -> d` ($d=2,3,4$) | **`-1.058388`** | **`-0.237993`** | `+0.355651` | For `s_d` with $w_0^{\text{q}_3}$: `-0.620 -> -0.503 -> -0.355` (drifts up because $\alpha_1(\sum e)^2 = 1.2677 > 1$) |
| `C_7^3 -> d` ($d=3,4,5$) | **`-1.257626`** | **`-0.012029`** | `+0.724129` | **`w0 = 0` exact** — `fixed_norm = schur_norm` for **all** $d \ge 3$! |
| `C_7^4 -> d` ($d=4,5$) | **`-1.257736`** | **`-0.019076`** | `+0.712984` | **`w0 = 0` exact** — `fixed_norm = schur_norm` for **all** $d \ge 4$! |

**Can `w = e^{\otimes(d-d_0)} \otimes z` cap $\rho = M^{1/d}$ below $\vartheta(C_5)$ or $\vartheta(C_7)$?**
- On $C_5$: **NO** (provably impossible — optimal $C_5^{2k}$ codes achieve $\rho = \sqrt{5}$ with zero hits on `A=(0^{d-2},2,2)`).
- On $C_7$: **NO** as a standalone asymmetric/non-`q_k` localizer, because any distribution with $p(0^{d-2}, 3, 3) = 0$ (or modified pair correlations away from $s_d$) makes $L(x_{\tilde A}) = 0$ trivially. It strictly refutes the `s_d` / `q_k` correlation ansatz, not general $\rho = \vartheta(C_7)$ distributions.

---

## Part C: Growing $m = \gamma d$ Diagnosis & $C_5$ Null-Separation

Using the Pinning Theorem construction $A_0 \subset \{0, 2\}^{d_0-1} \times \{3\}$ with $r = \gamma d$ and $d_0 = \lceil \log_2(\gamma d) \rceil + 1$, embedding $\tilde A = \{0\}^{d-d_0} \times A_0$ with $w = e^{\otimes(d-d_0)} \otimes \delta_{(1,\dots,1)}$ yields the **exact all-$d$ diagonal inequality** on `s_d(\rho)` ($\mu_1 = \rho^d$, $\beta_{\text{eff}} = (\rho/\vartheta)^d$):
$$\left(\frac{\rho}{\vartheta}\right)^{\!d} \alpha_1^{\lceil \log_2(\gamma d) \rceil + 1} c^{\gamma d} \le 1 \;\xRightarrow{d\to\infty}\; \mathbf{\rho \le \vartheta \cdot c^{-\gamma}} \qquad \forall\, \gamma > 0!$$
Verified explicitly on `C_7^4 -> C_7^5` ($r=6, m=8$): `fv_v0 = 23.465792 = c^6`, `diag = -4.319154`, lifted `= -4.319154` (diff `5.33e-15`). On `C_5^3 -> C_5^4` ($r=4, m=6$): `fv_v0 = 3.647451 = c^4`, `diag = lifted = +2.457514` (diff `0.0`).

- **Sharp `C_5` null-separation (`PROVED`):** This exact bound kills `s_d(\sqrt{5})` on **$C_5$** for *every* $\gamma > 0$ (e.g., $\gamma = 0.25 \implies \rho \le 2.0623 < 2.2361$; $\gamma = 1.0 \implies \rho \le 1.6180$) — far below the direct (no-lift) local-realizability threshold $\gamma_{\text{crit}} = \frac{\ln(1/\alpha_1)}{\ln c}$ (`2.4875` on $C_5$, `1.4197` on $C_7$). Since $\Theta(C_5) = \sqrt{5}$, this **proves** growing-$m$ tensor-embedding refutes the **`s_d` ansatz**, NOT $\Theta(C_n) = \vartheta(C_n)$.
- **Exact cancellation on damped `q_m` (`PROVED`):** For `q_m` with $\beta_m = c^{-(m-2)} = c^{-r}$, the diagonal entry is $c^r(1 - c^{-r} \alpha_1^{d_0} c^r) = c^r(1 - \alpha_1^{d_0}) > 0$ (exact cancellation, matching the Two-Sided Pinning Theorem!).
- **Exact comparison against real optimal $C_5^d$ codes:**
  - `C_5^2` optimal ($M = 5$): `p_real(1,2) = 0.2` vs `s_2(1,2) = 0.0`; `p_real(2,2) = 0.0` vs `s_2(2,2) = 0.0764`; `p_real(0,2) = 0.0` vs `s_2(0,2) = 0.1236`. Its exact shift-averaged $M_2$ is strictly PSD (`min_eig = -1.27e-15`, `rank = 5`), unlike `s_2` (`min_eig = -0.0674`, Chunk 7).
  - `C_5^4` nonlinear keyed-flat ($M = 25$, 300 unordered pairs): `(0,0,1,2): 60`, `(0,1,1,2): 40`, `(0,1,2,2): 40`, `(1,1,1,2): 40`, `(1,1,2,2): 80`, `(1,2,2,2): 40` — **zero hits on `(0,0,2,2)`**.

---

## Open Takeaway for the Next Chunk

The `G_{N[0]}` tensor-embedding line is now **closed cleanly** on the `s_d` / `q_k` ansatz: we know the exact spectrum of $G_{C_n}$, the exact asymptotic scaling rate $c^{-1}$ of $\beta_m^{*,\text{Schur}}$, the exact `w_0 = 0` degree-4 homogeneous SoS witness on $C_7^{d\ge 3}$ (and tightened `d >= 4`), the `q_4` refutation at $m = 6$, and the exact `C_5`-symmetric growing-$m = \gamma d$ refutation of `s_d(\rho)`. To separate $\Theta(C_7) < \vartheta(C_7)$ from $\Theta(C_5) = \vartheta(C_5)$, an all-$d$ inequality **must break the symmetry between $C_5$ and $C_7$** (e.g., exploiting $C_7$'s `|1 - \vartheta/(2cos)| = 0.8412` vs $C_5$'s `0.3820`, $C_7$'s non-zero $g_1(3) = +0.2470$ vs $C_5$'s absent distance-3 class, or **general pair-correlation $p$** rather than fixed $s_d$!).

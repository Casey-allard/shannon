# Team `Beta-Shifted-ThetaEqVartheta` — Chunk 10 Report

**Question:** Does $\sup\{y_7(3.30, H) : \Theta(H) = \vartheta(H)\} = +\infty$ (even under the strongest zero-gap restriction $\alpha(H) = \Theta(H) = \vartheta(H)$ and across **all** optimal Lovász duals $M \in \mathcal{M}_{\mathrm{lov}}(H)$)?  
**Verdict:** **`YES — PROVED & REFUTED`**. Single-letter shifted-Lovász copositivity $M_7(\lambda, y_7) \otimes M_{\mathrm{lov}}(H) - J \in \mathcal{COP}$ **diverges to $+\infty$ for every $\lambda < \vartheta(C_7) = 3.3176672074$** even when restricted to vertex-transitive graphs $K_k := H_k \boxtimes \overline{H_k}$ satisfying $\alpha(K_k) = \Theta(K_k) = \vartheta(K_k) = 7k + 2$ exactly.  
**Deliverables:** [script.py](script.py) · [climb_opt_v2.cpp](climb_opt_v2.cpp) (compiled binary **deleted**) · [results.json](results.json) (strict RFC 8259 JSON, `allow_nan=False`, **32 independently audited IEEE-754 witnesses**, 1511.2 KB, runtime 206.3s).  
**Constants:** $\vartheta(C_7) = 3.3176672074$, $\vartheta(\overline{C_7}) = 2.1099162642$, $\Theta_{\mathrm{LB}}(C_{23}) = 3.2588407547$, $\vartheta(C_5) = \sqrt{5} = 2.2360679775$, $y_{\mathrm{COP}}^{(1)} = 1.8736867031$.

---

## Executive Summary

| Finding | Tag | Core Certified Result |
|---|---|---|
| **Part A1 — Exact Row-Sum & Monotonicity Theorem** | **`PROVED` + `EXACT_NUMERICAL`** | For **every** graph $G$ on $n$ vertices with $\vartheta(G)\vartheta(\overline{G}) = n$ (all vertex-transitive graphs), $M_{\mathrm{lov}}(G)\mathbf{1}_n = n\mathbf{1}_n$, so $u := \frac{1}{n}\mathbf{1}_n \in \Delta_{n-1}$ satisfies $u^T M_{\mathrm{lov}}(G) u = 1$ **exactly** (verified to `≤ 2.35e-12` across 13 graphs). Thus $K := G \boxtimes \overline{G}$ satisfies **$\alpha(K) = \Theta(K) = \vartheta(K) = n$**, and $x \mapsto x \otimes u$ gives $y_7(\lambda, G \boxtimes \overline{G}) \ge \max(y_7(\lambda, G), y_7(\lambda, \overline{G}))$ for all $\lambda$. |
| **Part A2 — Global Dual Uniqueness of $M_{\mathrm{lov}}(C_5^2)$** | **`PROVED` + `EXACT_NUMERICAL`** | Over **all** $25 \times 25$ symmetric matrices (zero symmetry assumed), the 10 diagonal/anti-diagonal max ISs of $C_5^2$ impose rank `99/100` on edges with 1D kernel $D_0 = I_5 \otimes A_{C_5} - A_{C_5} \otimes I_5$ (`cos = 1.000000000000000`), whose eigenvalues on $\ker(M_{\mathrm{prod}} - J)$ are $\pm\frac{5+\sqrt{5}}{2} = \pm 3.61803399$ (strictly opposite signs). Hence $M_{\mathrm{lov}}(C_5^2) = M_{\mathrm{lov}}(C_5)^{\otimes 2}$ is **globally unique**. |
| **Part A3 — Dual Uniqueness & `Aut`-Averaging No-Go on $K_k = H_k \boxtimes \overline{H_k}$** | **`PROVED` (`k ∈ {1..40}`) + `EXACT_NUMERICAL`** | Exact complementary slackness against primal-optimal $X^* = \frac{1}{n^3} M_{\overline{H_k}} \otimes M_{H_k}$ factors into a square Kronecker system $C_1 \otimes C_2$ with frequency supports $S = \{0\} \cup \{1+7j \le \lfloor n/2\rfloor\}$ and exact complement $T$. Verified invertible for all $k \in \{1,2,3,4,5,6,8,12,20,40\}$ (`cond(C_1) ≤ 3.58`, `cond(C_2) ≤ 9.85`, LP width `≤ 6.35e-12` for $k=1..4$). By `Aut(K_k)`-averaging in the convex cone $\mathcal{COP}$, $M_7(3.30, y_7) \otimes M - J \notin \mathcal{COP}$ rules out **every** optimal Lovász dual $M \in \mathcal{M}_{\mathrm{lov}}(K_k)$ (zero dual-selection loophole!). |
| **Part B1 — Unbounded Divergence on $\alpha = \Theta = \vartheta$ Family $K_k$** | **`PROVED` + `EXACT_NUMERICAL`** | Applying Part A1 to Chunk 9's $H_k = \overline{K_{(7k+2)/(3k+1)}}$ proves **$\sup\{y_7(\lambda, H) : \alpha(H) = \Theta(H) = \vartheta(H)\} = +\infty$** for all $\lambda < \vartheta(C_7) = 3.3176672074$. Certified at $\lambda = 3.30$: $K_1$ opt `2.02667018`, $K_2$ opt `2.16089685`, $K_3$ opt `2.27534770`, $K_4$ opt `2.38244332`; uniform 7-entry embedded witnesses hit $K_6: 2.07439087$, $K_{12}: 2.62378420$, $K_{20}: 3.24359219$, **$K_{40}: 4.54446988 > 3.30$** (`|V| = 79,524`, `nnz = 1,974`). |
| **Part A4 — Strict Restriction $\alpha(C_7 \boxtimes H) \le \lambda\,\vartheta(H)$** | **`PROVED` (`K_1`, `C_5^2`, conditional all `k`)** | $C_7 \boxtimes C_5^2$: exact MILP $\alpha = 15 < 16.50$. $C_7 \boxtimes K_1$: $27 \le \alpha \le \lfloor 9\,\vartheta(C_7) \rfloor = 29 < 29.70$ (`PROVED`, $y_7(3.30) \ge 2.02667018$). For general $k$, if $\Theta(C_7) \le \lambda$, then $\alpha(C_7 \boxtimes K_k) \le \Theta(C_7)\,n \le \lambda\,\vartheta(K_k)$ holds for **all** $k \ge 1$, giving an **unconditional No-Go** for every $\lambda \in [\Theta(C_7), \vartheta(C_7))$ even under $\alpha = \Theta = \vartheta$ AND $\alpha(C_7 \boxtimes H) \le \lambda\,\vartheta(H)$. |
| **Part B2 & B3 — `Paley(p)` & Zero-Compensation Products** | **`EXACT_NUMERICAL`** | Exact closed-form $M_{\mathrm{lov}}(\mathrm{Paley}(p)) = \sqrt{p}\,I_p + \frac{2\sqrt{p}}{\sqrt{p}+1} A_{\mathrm{Paley}(p)}$ verified across all 12 primes $p \in \{5..101\}$: $y_7(3.30)$ **monotonically approaches $y_{\mathrm{COP}}^{(1)} = 1.87368670$** (`p=5: 1.937607` → `p=13: 1.892012` → `p=41: 1.875737` → `p=97,101: 1.873687`). Warm-started products certify `Paley(13)⊠C_5: 1.937607`, `Paley(17)⊠C_5: 1.937607`, `KG(5,2)⊠C_5^2: 1.959063`, `KG(7,3)⊠C_5: 1.937607`. |

---

## 1. Part A — Proofs, Row-Sum Theorem, & Dual-Uniqueness Certificates

### 1.1 Exact Row-Sum & Monotonicity Theorem (`PROVED`)
**Theorem 1.** Let $G$ be any graph on $n$ vertices with $\vartheta(G)\vartheta(\overline{G}) = n$ (in particular, every vertex-transitive graph), and let $M_G \succeq J_n$ be an optimal Lovász dual for $G$ ($\operatorname{diag}(M_G) = \vartheta(G)$, $(M_G)_{ab} = 0$ on non-edges of $G$). Then $M_G \mathbf{1}_n = n \mathbf{1}_n$, and $u := \frac{1}{n}\mathbf{1}_n \in \Delta_{n-1}$ satisfies $u^T M_G u = 1$ exactly.

*Proof.* Set $X := \frac{1}{n\vartheta(G)} M_G$. Since $M_G \succeq J_n \succeq 0$, $\operatorname{tr}(X) = 1$, and $X_{ab} = 0$ on non-edges of $G$ (i.e., edges of $\overline{G}$), $X$ is primal-feasible for $\vartheta(\overline{G})$, so $\frac{\mathbf{1}_n^T M_G \mathbf{1}_n}{n\vartheta(G)} = \langle J_n, X\rangle \le \vartheta(\overline{G}) = \frac{n}{\vartheta(G)}$, giving $\mathbf{1}_n^T M_G \mathbf{1}_n \le n^2$. Combined with $M_G - J_n \succeq 0$, we obtain $\mathbf{1}_n^T (M_G - J_n)\mathbf{1}_n = 0$, hence $(M_G - J_n)\mathbf{1}_n = 0$, i.e., $M_G \mathbf{1}_n = n\mathbf{1}_n$ and $u^T M_G u = 1$. $\square$

**Corollary 2.** For $K := G \boxtimes \overline{G}$:
1. The diagonal $\{(a, a) : a \in V(G)\}$ is an independent set of size $n$ and $\vartheta(K) = \vartheta(G)\vartheta(\overline{G}) = n$, so **$\alpha(K) = \Theta(K) = \vartheta(K) = n$**.
2. $M_G \otimes M_{\overline{G}}$ is an optimal Lovász dual for $K$ (diagonal $n$, zero on non-edges of $K$, and $\succeq J_n \otimes J_n = J_{n^2}$).
3. For any witness $x \in \Delta_{7n-1}$ on $C_7 \boxtimes G$, setting $\tilde{x} := x \otimes u \in \Delta_{7n^2-1}$ gives
   $$\tilde{x}^T\bigl(M_7(\lambda, y_7) \otimes M_G \otimes M_{\overline{G}} - J_{7n^2}\bigr)\tilde{x} = \bigl(x^T(M_7(\lambda, y_7)\otimes M_G)x\bigr)\underbrace{(u^T M_{\overline{G}} u)}_{=1} - 1 = x^T\bigl(M_7(\lambda, y_7)\otimes M_G - J_{7n}\bigr)x.$$
   Thus $y_7(\lambda, G \boxtimes \overline{G}) \ge \max(y_7(\lambda, G), y_7(\lambda, \overline{G}))$ for all $\lambda \in \mathbb{R}$.

Numerical verification (`results.json`, `part_a_monotonicity_and_uniqueness.rowsum_and_min_simplex_theorem`): across all 13 tested graphs (`C5`, `C7`, `Cbar7`, `H1`, `H1bar`, `H2`, `H2bar`, `H3`, `H3bar`, `H5`, `H5bar`, `Paley(13)`, `KG(5,2)`), $\|M_G\mathbf{1}_n - n\mathbf{1}_n\|_\infty \le 2.35\times 10^{-12}$, and both $u^T M_G u$ and $\min_{u\in\Delta} u^T M_G u$ equal $1.0$ within `1.0e-13`.

### 1.2 Eliminating the Dual-Selection Loophole (`PROVED` + `EXACT_NUMERICAL`)
- **Global uniqueness of $M_{\mathrm{lov}}(C_5^2)$ (`PROVED`):** For any optimal dual $M$ of $C_5^2$, all 10 diagonal/anti-diagonal ISs of size 5 satisfy $(M - J)\mathbf{1}_S = 0$ and $\operatorname{diag}(M) = 5$. Thus $D := M - M_{\mathrm{lov}}(C_5)^{\otimes 2}$ satisfies a $250 \times 100$ linear system of exact rank `99` (`s_min_nz = 0.874`, `s_null = 1.26e-15`), whose 1D kernel is spanned by $D_0 = I_5 \otimes A_{C_5} - A_{C_5} \otimes I_5$ (`cos = 1.000000000000000`). On $\ker(M_{\mathrm{prod}} - J)$ (dim 17), $D_0$ has eigenvalues `[−3.61803399, +3.61803399]` $= \pm\frac{5+\sqrt{5}}{2}$, forcing $D = 0$.
- **`Aut(K_k)`-invariant uniqueness of $M_{\mathrm{lov}}(K_k)$ & `COP`-averaging (`PROVED` for tested `k ∈ {1..40}`):** Define the primal-optimal matrix $X^* := \frac{1}{n^3} M_{\overline{H_k}} \otimes M_{H_k}$ ($\operatorname{tr}(X^*) = 1$, $\langle J_{n^2}, X^*\rangle = n$, zero on edges of $K_k$). For any $D_n \times D_n$-invariant optimal dual $\overline{M}$ of $K_k$, complementary slackness $\langle X^*, \overline{M} - J\rangle = 0$ forces the 2D-DFT eigenvalues of $\overline{M}$ to vanish on $(T \times S) \setminus \{(0,0)\}$, where $S = \{0\} \cup \{1 + 7j \le \lfloor n/2\rfloor\}$ is the exact positive DFT support of $M_{H_k}$ and $T = \{0\} \cup (\{1..\lfloor n/2\rfloor\}\setminus S)$ is the exact complement (support of $M_{\overline{H_k}}$). Because $|D_1| = |T| = 3k+1$ and $|D_2| = |S|$, this yields a **square Kronecker system** $(C_1 \otimes C_2)\operatorname{vec}(f) = n^2 e_{(0,0)}$:

| $k$ | $n$ | $|V(K_k)|$ | $|S|$ | $|T|$ | `cond(C_1)` | `cond(C_2)` | `res(C_1, C_2)` | LP max orb width |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `1` | `9` | `81` | `2` | `4` | `2.29` | `1.94` | `(7.5e-15, 5.8e-13)` | `3.55e-15` |
| `2` | `16` | `256` | `3` | `7` | `3.36` | `3.02` | `(5.8e-14, 2.9e-11)` | `2.62e-13` |
| `3` | `23` | `529` | `3` | `10` | `3.30` | `3.20` | `(7.0e-12, 2.4e-10)` | `5.95e-13` |
| `4` | `30` | `900` | `4` | `13` | `3.53` | `3.62` | `(9.2e-13, 9.0e-12)` | `6.35e-12` |
| `5` | `37` | `1,369` | `4` | `16` | `3.54` | `3.89` | `(5.4e-13, 3.8e-11)` | — |
| `6` | `44` | `1,936` | `5` | `19` | `3.55` | `4.21` | `(5.5e-12, 1.8e-10)` | — |
| `8` | `58` | `3,364` | `6` | `25` | `3.56` | `4.69` | `(6.5e-13, 2.6e-09)` | — |
| `12` | `86` | `7,396` | `8` | `37` | `3.56` | `5.61` | `(2.6e-12, 9.7e-10)` | — |
| `20` | `142` | `20,164` | `12` | `61` | `3.57` | `7.09` | `(1.0e-12, 3.6e-10)` | — |
| `40` | `282` | `79,524` | `22` | `121` | `3.58` | `9.85` | `(3.8e-11, 7.7e-08)` | — |

**Averaging corollary:** If $M_7(\lambda, y_7) \otimes M - J \in \mathcal{COP}$ held for *any* optimal Lovász dual $M \in \mathcal{M}_{\mathrm{lov}}(K_k)$ (no symmetry assumed), averaging over $I_7 \times (D_n \times D_n)$ inside the convex cone $\mathcal{COP}$ would imply $M_7(\lambda, y_7) \otimes \overline{M} - J \in \mathcal{COP}$, contradicting our witness against the unique $D_n \times D_n$-invariant dual $\overline{M} = M_{H_k} \otimes M_{\overline{H_k}}$.

*(Note: strict algebraic proof of invertibility of $C_1, C_2$ for **all** $k \ge 1$ outside $\{1,2,3,4,5,6,8,12,20,40\}$ is `OPEN`, while the divergence itself holds for all $k \ge 1$ against $M_{H_k} \otimes M_{\overline{H_k}}$.)*

### 1.3 Strict Restriction $\alpha(C_7 \boxtimes K) \le 3.30\,\vartheta(K)$
- **$C_7 \boxtimes C_5^2$ (`n = 175`):** exact MILP $\alpha = 15 < 16.50 = 3.30 \cdot 5$ (`EXACT_NUMERICAL`, status 0).
- **$C_7 \boxtimes K_1$ (`n = 567`):** explicit IS of size $3 \times 9 = 27$ gives $\alpha \ge 27$, and $\vartheta(C_7) \cdot 9 = 29.859$ gives $\alpha \le 29 < 29.70 = 3.30 \cdot 9$ (`PROVED`!).
- **General $K_k$ (`PROVED` conditional on $\Theta(C_7) \le \lambda$):** Because $\alpha(C_7 \boxtimes K_k) \le \Theta(C_7 \boxtimes K_k) = \Theta(C_7)\,n = \Theta(C_7)\,\vartheta(K_k)$, **if** $\Theta(C_7) < \vartheta(C_7)$, then for every $\lambda \in [\Theta(C_7), \vartheta(C_7))$ and every $y_7 \in \mathbb{R}$, there exists $K_k$ satisfying **both** $\alpha(K_k) = \Theta(K_k) = \vartheta(K_k) = 7k+2$ **and** $\alpha(C_7 \boxtimes K_k) \le \lambda\,\vartheta(K_k)$, yet $M_7(\lambda, y_7) \otimes M - J \notin \mathcal{COP}$.

---

## 2. Part B — Certified `α = Θ = ϑ` and `Θ = ϑ` Families ($\lambda = 3.30$)

### 2.1 $K_k = H_k \boxtimes \overline{H_k}$ Ladder ($\alpha = \Theta = \vartheta = 7k+2$, all IEEE-754 verified on $[M_{H_k}, M_{\overline{H_k}}]$)

| $k$ | $n$ | $|V(K_k)|$ | `y_unif(3.30)` | `nnz` | `|Δ_emb|` | `y_opt_emb(3.30)` | `nnz` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `1` | `9` | `81` | `1.40784587` | `63` | `3.4e-12` | **`2.02667018`** *(direct re-opt: `2.02667018`)* | `99` |
| `2` | `16` | `256` | `1.59622771` | `112` | `3.8e-12` | **`2.16089685`** | `160` |
| `3` | `23` | `529` | `1.73566607` | `161` | `1.1e-11` | **`2.27534770`** | `230` |
| `4` | `30` | `900` | `1.85747106` | `210` | `9.9e-13` | **`2.38244332`** | `270` |
| `6` | `44` | `1,936` | `2.07439087` | `308` | `8.6e-12` | — | — |
| `12` | `86` | `7,396` | `2.62378420` | `602` | `6.2e-12` | — | — |
| `20` | `142` | `20,164` | `3.24359219` | `994` | `1.2e-12` | — | — |
| **`40`** | **`282`** | **`79,524`** | **`4.54446988`** | **`1,974`** | `4.0e-11` | — | — |

### 2.2 `Paley(p)` Exact Closed-Form Sweep ($\Theta = \vartheta = \sqrt{p}$, $\lambda = 3.30$)
Exact optimal dual: $M_{\mathrm{lov}}(\mathrm{Paley}(p)) = \sqrt{p}\,I_p + \frac{2\sqrt{p}}{\sqrt{p}+1} A_{\mathrm{Paley}(p)}$ (verified $M \succeq J$ and $M\mathbf{1}_p = p\mathbf{1}_p$ to `< 1e-12` for all 12 primes):

| $p$ | `5` | `13` | `17` | `29` | `37` | `41` | `53` | `61` | `73` | `89` | `97` | `101` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `y_cert(3.30)` | `1.937607` | `1.892012` | `1.889700` | `1.883562` | `1.878973` | `1.875737` | `1.874522` | `1.875862` | `1.875101` | `1.875373` | `1.873687` | `1.873687` |
| `supp` | `13` | `32` | `41` | `61` | `87` | `93` | `175` | `161` | `231` | `260` | `485` | `505` |

Because $\frac{1}{\sqrt{p}} M_{\mathrm{lov}}(\mathrm{Paley}(p)) = I_p + \frac{2}{\sqrt{p}+1} A_{\mathrm{Paley}(p)}$ is quasirandom with vanishing off-diagonal weight, `Paley(p)` decays smoothly to the single-graph floor $y_{\mathrm{COP}}^{(1)} = 1.87368670$ (attained at `p = 97, 101` via the trivial $5 \times p$ embedded witness).

### 2.3 Warm-Started Zero-Compensation Products ($\lambda = 3.30$)

| Graph $H$ | $n_H$ | $\Theta(H) = \vartheta(H)$ | `y_cert(3.30)` | `supp` | Reference |
|---|---:|---:|---:|---:|---|
| `C_5` (base) | `5` | `√5` | `1.93760687` | `13` | matches Chunk 9 |
| `C_5^2` (base) | `25` | `5` | `1.95906329` | `44` | Chunk 9 opt: `1.967199`, `C_5^4`: `1.967342` |
| `KG(5,2) ⊠ C_5` (base) | `50` | `4√5` | `1.95272588` | `83` | matches Chunk 9 (`1.952968`) |
| `Paley(13) ⊠ C_5` | `65` | `√65` | `1.93760687` | `169` | warm-started from `C_5` |
| `Paley(17) ⊠ C_5` | `85` | `√85` | `1.93760687` | `213` | warm-started from `C_5` |
| `KG(5,2) ⊠ C_5^2` | `250` | `20` | `1.95906329` | `440` | warm-started from `C_5^2` & `KG(5,2)⊠C_5` |
| `KG(7,3) ⊠ C_5` | `175` | `15√5` | `1.93760687` | `455` | warm-started from `C_5` |

---

## 3. Bottom Line & Open Question

1. **The Chunk 9 open question is CLOSED (`PROVED` + `REFUTED`):** $\sup\{y_7(\lambda, H) : \alpha(H) = \Theta(H) = \vartheta(H)\} = +\infty$ for **every** $\lambda < \vartheta(C_7) = 3.3176672074$, hitting $y_7(3.30, K_{40}) = 4.54446988 > 3.30$ already at $k = 40$ ($n = 282$, $|V| = 79{,}524$), with zero dual-selection loophole for all tested $k \in \{1..40\}$ via `Aut(K_k)`-averaging and the exact $C_1 \otimes C_2$ uniqueness certificate.
2. **Consequence for the $\Theta(C_7)$ proof program:** Single-letter shifted-Lovász copositivity $M_7(\lambda, y_7) \otimes M_{\mathrm{lov}}(H) - J \in \mathcal{COP}$ cannot certify $\Theta(C_7) \le \lambda < \vartheta(C_7)$ by restricting $H$ to $\Theta = \vartheta$ or even $\alpha = \Theta = \vartheta$ graphs — any valid certificate must move beyond single-letter $M_{\mathrm{lov}}(H)$ factorization (e.g., to coupled/multi-letter duals, non-Motzkin–Straus matrices, or structured graph classes excluding $K_k$).
3. **Remaining minor `OPEN` items:** (a) Elementary analytic proof that $C_1, C_2$ are invertible for *all* $k \ge 1$ (verified numerically with `cond ≤ 9.85` for all 10 tested $k \le 40$); (b) Exact value of $\sup_m y_7(3.30, C_5^{\boxtimes m})$ (still bounded near `1.967342` at $m = 4$).

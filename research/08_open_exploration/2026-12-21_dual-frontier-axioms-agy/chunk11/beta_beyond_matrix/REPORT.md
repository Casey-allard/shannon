# Team `Beta-Beyond-Matrix-Corners` — Chunk 11 Report

**Program:** Dual-Frontier First-Principles Program for $\Theta(C_7)$ (`chunk11/beta_beyond_matrix/`)  
**Reproducibility:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py`  
**Runtime:** `34.416 s`, exit `0`, **zero warnings under `-W error`** (`-m py_compile` clean)  
**Deliverables:** [script.py](script.py) · [results.json](results.json) (`37.3 KB`, strict RFC 8259 JSON, `allow_nan=False`) · [REPORT.md](REPORT.md)  
**Constants:** $\vartheta(C_7) = 3.3176672074$, $\vartheta(\overline{C_7}) = 2.1099162642$, $\sqrt{5} = 2.2360679775$, $\Theta_{\mathrm{LB}}(C_{23}) = 3.2588407547$, $1/\vartheta(C_7) = 0.3014166086$, $1/\Theta_{\mathrm{LB}} = 0.3068575818$, $2^{h(1/3)} = 1.8898815748$.

---

## Executive Summary

| Part | Headline Result | Tag |
|---|---|---|
| **Part A — Haemers Rank $\mathcal{H}_f^{\mathbb{F}_q}$ on $H_k, \overline{H_k}, K_k, C_7 \boxtimes H_k$** | Proved **three all-field theorems**: (A1) $\operatorname{minrk}_{\mathbb{F}}(H_k) = 3$ for all $k \ge 1$; (A2) $\mathcal{H}_f^{\mathbb{F}}(\overline{C_{2m+1}}) = \frac{2m+1}{m} = \bar{\chi}_f$ for all $m \ge 2$, locking $\mathcal{H}_f^{\mathbb{F}}(H_k) \in [\frac{9}{4}, \frac{7k+2}{3k+1}] \to \frac{7}{3}$ (strictly $> \vartheta(H_k) \to 2.109916$, **non-Lovász!**); (A3) $\operatorname{minrk}_{\mathbb{F}}(\overline{H_k}) \ge 3k+2$ for all $k \ge 1$ (`Hbar_1=5`, `Hbar_2=8` circulant, `Hbar_3 ∈ [11, 12]`). Also proved **$\operatorname{minrk}_{\mathbb{F}_2}(C_5^2) \ge 6 > 5$** (`11,525` nodes) and sharp rank separation: $\operatorname{rank}_{\mathbb{R}}(M_{\mathrm{lov}}(K_k)) = (k+2)(6k+1) = O(k^2)$ vs $\operatorname{minrk}_{\mathbb{F}}(H_k) = 3 = O(1)$ and $\operatorname{minrk}_{\mathbb{F}}(K_k) \le O(k)$. | **`PROVED` + `EXACT_NUMERICAL`** |
| **Part B — Stress-Test Shrunk `F1c` on $\mathcal{P}_{\min} \cup \{H_k, \overline{H_k}, K_1\}$** | Proved **$\alpha(C_7 \boxtimes K_1) = 27$ exact** (and **$\alpha(C_7 \boxtimes K_k) = 3(7k+2)$** for $k=1..5$) and **$\max h_{\operatorname{TH}(\overline{H_k})}(m) = 3.0$** (`max r_0 = 1/3`) exact for $k=1..5$. On $K_1$, $\mathbf{1}^T y \le 9$ is **unshrinkable**, $K_1$ contains an **exact induced $\overline{C_7}$** (`emb = [0,9,18,27,36,46,80]`, $h_{\operatorname{TH}} = 3.317667$), and our explicit `8`-IS $I_8$ + $y_t \in \operatorname{TH}(\overline{K_1})$ **defeats all 324 $D_9 \times D_9$ $\overline{C_7}$-pullback cuts** and $\mathbf{1}^T y \le 9$ while violating $r_0 m(I_8)^T y_t = 1 + r_0 t > 1$ for **every $r_0 \in (0.301417, 0.306858]$**! Under *full dynamic product-level shrinking*, $K_1$ remains consistent (`STAB`, $u=\frac{1}{9}\mathbf{1}_{81}$, and $\operatorname{TH}(C_9)\otimes\operatorname{TH}(\overline{C_9})$ max `3.000000` all survive). | **`PROVED` + `EXACT_NUMERICAL`** |
| **Part C — Two Genuinely Non-Matrix Functionals (12-Graph Screen)** | (1) **Tao 3-tensor slice rank** $\operatorname{SR}_3^{\mathbb{F}_2}(G)$: exhaustively proved `C_5 = 3`, `Cbar_7 = 3`, `Cbar_9 = H_1 = 3`, **`C_7 = 4`** (`135,800` `(2,1,0)` + `2,871/2,871` `(1,1,1)` = `0` hits) — **REFUTED** (fails Gate 1 & lacks universal $\otimes$-submultiplicativity). (2) **Strassen 3-tensor $\mathrm{SL}_n^3$ capacity** $F_{(1/3,1/3,1/3)}(T_G)$: uniform $T_G$ is semistable at `n` (`C_5, C_7, Cbar_7, P_6, H_1`; `K_2` rank-1 core `=1.0`); binary cubic $W_3$ proves $T_{iii}=1$ does **not** prevent $\mathrm{SL}_n^3$ nullcones (`K_2: 1.889882 < 2`, `C_7: 6.669645 < 7`); clique-cover rank-1 gives `4.0` on $C_7$; diagonal slice locks all flattening ranks $\ge \operatorname{minrk}_{\mathbb{F}}(G) = 4$. | **`PROVED` + `REFUTED` / `NO WITNESS < 4.0`** |

---

## 1. Part A — Exact Haemers Rank $\mathcal{H}_f^{\mathbb{F}_q}$ & Spectrum Contrast vs. $M_{\mathrm{lov}}$

Here $H_k := \overline{K_{(7k+2)/(3k+1)}}$ ($n = 7k+2$, $d = 3k+1$, $\alpha(H_k)=2$, $\omega(H_k)=d$), $\overline{H_k} = K_{n/d}$, and $K_k := H_k \boxtimes \overline{H_k}$ ($\alpha = \Theta = \vartheta = n$). All witness matrices were verified to fit $G$ with exact mod-$q$ Gaussian elimination for $q \in \{2, 3, 5, 7\}$.

### 1.1 Three Exact All-Field Theorems (`PROVED`)
1. **Theorem A1 ($\operatorname{minrk}_{\mathbb{F}}(H_k) = 3$ for all $k \ge 1$ and all fields $\mathbb{F}$):**  
   Upper bound: the 3-clique cover $\{0..d-1\}, \{d..2d-1\}, \{2d..n-1\}$ gives rank `3` over every $\mathbb{F}_q$. Lower bound: $\overline{H_k}$ contains an odd cycle (length $n$ for odd $k$, and length `9` via step $d$ plus chord $d+1$ for even $k$). If $M = U^T V$ had rank `2`, orthogonality $u_i^T v_j = 0$ on edges of $\overline{H_k}$ forces $[v_{i-1}] = [v_{i+1}]$ in $\mathbb{PG}(1, \mathbb{F})$ along the odd cycle, collapsing all $[v_i]$ and contradicting $u_i^T v_i \neq 0$.
2. **Theorem A2 ($\mathcal{H}_f^{\mathbb{F}}(\overline{C_{2m+1}}) = \frac{2m+1}{m} = \bar{\chi}_f(\overline{C_{2m+1}})$ for all $m \ge 2$ and all fields $\mathbb{F}$):**  
   For any $t$-fold independent-set blowup representation $U_i, V_i \in \mathbb{F}^{r\times t}$ ($r = 2t + s$) with $U_i^T V_i = I_t$ and $U_i^T V_{i+1} = 0$ on $C_{2m+1}$, both $\operatorname{col}(V_i), \operatorname{col}(V_{i+2}) \subseteq \operatorname{col}(U_{i+1})^\perp$ (dim $t+s$), so $\dim(V_i \cap V_{i+2}) \ge t - s$. Inducting inside each $t$-dimensional $V_{2j}$ yields $\dim(V_0 \cap V_2 \cap \dots \cap V_{2m}) \ge t - ms$. Since $U_0^T V_{2m} = 0$ while $U_0^T V_0 = I_t$, we have $V_0 \cap V_{2m} = \{0\}$, forcing $s \ge t/m$ and $r/t \ge 2 + 1/m$.  
   **Corollary:** Since $\operatorname{odd\_girth}(\overline{H_k}) = 9$ for all $k=1..5$ ($m=4$), every $H_k$ satisfies **$2.25 = \frac{9}{4} \le \mathcal{H}_f^{\mathbb{F}}(H_k) \le \frac{7k+2}{3k+1} \to \frac{7}{3}$**, strictly **above** $\vartheta(H_k) \to 2.109916$. Verified exactly on $H_1[\overline{K_t}]$ ($H_1 \cong \overline{C_9}$ via $i \mapsto 4i \bmod 9$) for $q \in \{2,3,5,7\}$: `t=1: 3/1 = 3.0`, `t=2: 5/2 = 2.5`, `t=3: 7/3 = 2.3333`, `t=4: 9/4 = 2.25`.
3. **Theorem A3 ($\operatorname{minrk}_{\mathbb{F}}(\overline{H_k}) \ge 3k+2 = d+1$ for all $k \ge 1$ and all fields $\mathbb{F}$):**  
   Fix the $d$-IS $I = \{0..d-1\}$ of $\overline{H_k}$ so $M[I,I]=I_d$, writing $M[d+r, d+s'] = \sum_{t\in N(d+r)\cap N(d+s')\cap I} c_{d+r,t} d_{t,d+s'}$. Since $N(d+r)\cap I = \{\max(0,r-k)..r\}$, induction on $r = 0..d-1$ proves $c_{d+r,r} \neq 0$ and $d_{r,d+s'} = 0$ for all $r < s' \le \min(n-d-1, r+k)$. At $s' = d$ (vertex $2d$), every $t \in N(2d)\cap I = \{d-k..d-1\}$ satisfies $d_{t,2d} = 0$, forcing $M_{2d,2d} = 0$, contradiction. *(Verified step-by-step for all $k = 1..5$.)*

### 1.2 Exact Table: Haemers Rank vs. `M_lov` Spectrum ($q \in \{2, 3, 5, 7\}$)

| $k$ | $n$ | $\vartheta(H_k)$ | $\operatorname{minrk}(H_k)$ | $\mathcal{H}_f(H_k)$ Range | $\operatorname{rk}(M_{\mathrm{lov}}(H_k))$ | $\vartheta(\overline{H_k})$ | $\operatorname{minrk}(\overline{H_k})$ | $\bar{\chi}(\overline{H_k})$ | $\operatorname{rk}(M_{\mathrm{lov}}(\overline{H_k}))$ | $\operatorname{rk}(M_{\mathrm{lov}}(K_k))$ | $\operatorname{minrk}(K_k)$ UB |
|---:|---:|---:|---:|---|---:|---:|---|---:|---:|---:|---:|
| `1` | `9` | `2.064178` | **`3`** | **`[2.2500, 2.2500]`** | `3` | `4.360090` | **`5`** | `5` | `7` | `21` | `14` (`χ̄`) / `15` (`⊗`) |
| `2` | `16` | `2.079132` | **`3`** | `[2.2500, 2.2857]` | `4` | `7.695518` | **`8`** *(circ. $I+A_8$!)* | `8` | `13` | `52` | `24` |
| `3` | `23` | `2.086067` | **`3`** | `[2.2500, 2.3000]` | `5` | `11.025530` | `[11, 12]` | `12` | `19` | `95` | `36` |
| `4` | `30` | `2.090159` | **`3`** | `[2.2500, 2.3077]` | `6` | `14.352975` | `[14, 15]` | `15` | `25` | `150` | `45` |
| `5` | `37` | `2.092894` | **`3`** | `[2.2500, 2.3125]` | `7` | `17.678867` | `[17, 19]` | `19` | `31` | `217` | `57` |

- **$C_7 \boxtimes H_k$:** `k=1` (`n=63`): exact `α = 6`, `ϑ = 6.848255`, exact `χ̄ = 11` (verified rank `11` over all $q\in\{2,3,5,7\}$, `< 4×3=12`), `χ̄_f = 7.875`. `k=2` (`n=112`): `α = 6`, `ϑ = 6.897869`, `χ̄_f = 8.0`. `k=3` (`n=161`): `α = 6`, `ϑ = 6.920878`, `χ̄_f = 8.05`.
- **$C_5^2$ (`n=25`):** Exhaustive $\mathbb{F}_2$ backtracking (`11,525` nodes) proves **`minrk_{F_2}(C_5^2) ≠ 5`**, hence **`minrk_{F_2}(C_5^2) ∈ [6, 8]`** (strictly $> \alpha = \Theta = \vartheta = 5$; exact `χ̄(C_5^2) = 8`, `χ̄_f = 6.25`).
- **$K_1$ (`n=81`):** `α = Θ = ϑ = 9`, exact `χ̄ = 14` (rank `14` over all $q\in\{2,3,5,7\}$, `< 3×5=15`), `χ̄_f = 10.125`.
- **Asymptotic contrast vs. $M_{\mathrm{lov}}$:** $\operatorname{rank}_{\mathbb{R}}(M_{\mathrm{lov}}(H_k)) = k + 2$ and $\operatorname{rank}_{\mathbb{R}}(M_{\mathrm{lov}}(K_k)) = (k+2)(6k+1) = O(k^2)$ diverge as $k \to \infty$, while $\operatorname{minrk}_{\mathbb{F}}(H_k) = 3 = O(1)$ and $\operatorname{minrk}_{\mathbb{F}}(K_k) \le 3\lceil(7k+2)/2\rceil = O(k)$ remain non-Lovász and strictly separated from $\vartheta(H_k)$.

---

## 2. Part B — Stress-Test of Shrunk `F1c` ($r_0 \in (0.301417, 0.306858]$)

### 2.1 Exact Theorems on $C_7 \boxtimes K_k$ and $C_7 \boxtimes H_k$ (`PROVED`)
- **Theorem B1 ($\alpha(C_7 \boxtimes K_1) = 27$ exact; $\alpha(C_7 \boxtimes K_k) = 3(7k+2)$ for $k=1..5$):**  
  Because $\gcd(3k+1, 7k+2) = 1$, the edges of step $\pm(3k+1)$ in $\overline{H_k}$ form a Hamiltonian cycle $C_{7k+2}$. On every edge $\{b, b+1\}$ of this cycle, the induced subgraph is $C_7 \boxtimes H_k \boxtimes K_2$, whose independence number is $\alpha(C_7 \boxtimes H_k) = 6$ (verified exact by `HiGHS` MILP with no time limit for all $k = 1..5$). Summing $m_b + m_{b+1} \le 6$ around $C_{7k+2}$ gives $2|I| \le 6(7k+2) \implies \alpha(C_7 \boxtimes K_k) \le 3(7k+2)$. Matched by $\{0,2,4\} \times \{(a,a) : a\in\mathbb{Z}_{7k+2}\}$ (verified `0` edges on the full `567`-vertex $C_7 \boxtimes K_1$).
- **Theorem B2 ($\max_{I \in \operatorname{IS}(C_7 \boxtimes H_k)} h_{\operatorname{TH}(\overline{H_k})}(m(I)) = 3.0$ exact for $k = 1..5$, $\max r_0 = 1/3$):**  
  Since $\alpha(C_7 \boxtimes H_k) = 6 < 7$, by pigeonhole some fiber $S_{u_0} = \emptyset$. The remaining 6 indices pair into 3 consecutive pairs $\{u_0+1, u_0+2\}, \{u_0+3, u_0+4\}, \{u_0+5, u_0+6\}$, each forming an IS of $H_k$ (= clique of $\overline{H_k}$) with $y$-sum $\le 1$, giving $m(I)^T y \le 3.0$. Attained exactly by step-$d$ $P_6$ embeddings (`CLARABEL` verified `3.000000` for $k=1..5$).

### 2.2 $\mathcal{P}_{\min} \cup \{H_1..H_5, \overline{H_1}..\overline{H_3}\}$ Shrinkage Table

| Graph $B$ | $n$ | `max h_TH(Bbar)` | `max r_0` (unshrunk) | `sum(m)` | Method |
|---|---:|---:|---:|---:|---|
| `Cbar_7` | `7` | **`3.317667`** | **`0.301417`** | `7` | exact MILP alt (`1/ϑ(C_7)`) |
| `Hbar_8` | `8` | **`3.301694`** | **`0.302875`** | `8` | exact MILP alt (`1/ϑ(H_8)`) |
| `Petbar` | `10` | `3.236068` | `0.309017` | `7` | exact MILP alt ($1+\sqrt{5}$) |
| `C_5` / `Pet` | `5/10` | `3.196558` | `0.312837` | `7` | exact MILP alt |
| `C_7` | `7` | `3.083872` | `0.324268` | `10` | exact MILP alt |
| `G_27` | `27` | `3.064178` | `0.326352` | `17` | greedy+LS alt (LB) |
| `Hbar_2` | `16` | `3.062020` | `0.326582` | `23` | exact MILP alt |
| `Hbar_1 = C_9` | `9` | `3.046520` | `0.328243` | `13` | exact MILP alt |
| `C_13` | `13` | `3.020470` | `0.331074` | `19` | exact MILP alt |
| `H_1..H_5` (`Cbar_9`) | `9..37` | **`3.000000`** | **`0.333333`** | `6` | exact Theorem B2 |
| `K_2, P_3, C_4, P_6, H_8` | `2..8` | `3.000000` | `0.333333` | `3–6` | exact MILP alt |
| `Hbar_3` | `23` | `≥ 3.000000` | `≤ 0.333333` | `30` | greedy+LS alt (LB only) |

### 2.3 Exact $C_7 \boxtimes K_1$ Stress Test (Why $\overline{C_7}$-Pullback Shrinking Alone Fails!)
1. **$\mathbf{1}^T y \le 9$ is unshrinkable on $K_1$:** Since $\alpha(K_1) = \Theta(K_1) = \vartheta(K_1) = 9$, $\varphi(K_1) \ge 9$, and $u = \frac{1}{9}\mathbf{1}_{81} \in \operatorname{TH}(\overline{K_1})$ satisfies $\mathbf{1}^T u = 9$ and $r_0 m(I)^T u = r_0 |I|/9 \le 3 r_0 \le 0.920573 < 1$ for all $|I| \le 27$.
2. **Exact induced $\overline{C_7} \hookrightarrow K_1$ (`K_1 = Cbar_9 ⊠ C_9`):** `emb = [0, 9, 18, 27, 36, 46, 80]` (coords `[(0,0), (1,0), (2,0), (3,0), (4,0), (5,1), (8,8)]`) induces exact $\overline{C_7}$ inside $K_1$, giving $h_{\operatorname{TH}(\overline{K_1})}(\mathbf{1}_{\mathrm{emb}}) = 3.31766720$ (`max r_0 = 0.30141661 = 1/ϑ(C_7)`).
3. **Explicit `8`-IS pullback-defeating witness:** Let $I_8 := \{(u, \mathrm{emb}[u]) : u \in \mathbb{Z}_7\} \cup \{(0, (0,2))\}$ (verified `0` edges in $C_7 \boxtimes K_1$), and set $y_t := (1-t)y_{\mathrm{emb}} + t e_{(0,2)} \in \operatorname{TH}(\overline{K_1})$ with $t := 1 - \frac{1}{r_0 \vartheta(C_7)} > 0$. Because $\max_{g\in D_9\times D_9,\,g(\mathrm{emb})\neq\mathrm{emb}} y_{\mathrm{emb}}(g(\mathrm{emb})) = 2.36976229 < 3.258841$:

| $r_0$ | $1/r_0$ | $t$ | $\mathbf{1}^T y_t$ | $\max_{g\in D_9\times D_9} y_t(g(\mathrm{emb}))$ | $r_0\, m(I_8)^T y_t$ | Violation |
|---:|---:|---:|---:|---:|---:|---:|
| `0.301500` | `3.316750` | `0.000277` | `3.317026` | `3.316750` ($\le 1/r_0$) | **`1.00008339`** | **`+0.000083`** |
| `0.302000` | `3.311258` | `0.001932` | `3.313190` | `3.311258` ($\le 1/r_0$) | **`1.00058339`** | **`+0.000583`** |
| `0.304000` | `3.289474` | `0.008498` | `3.297972` | `3.289474` ($\le 1/r_0$) | **`1.00258339`** | **`+0.002583`** |
| `0.306858` | `3.258841` | `0.017731` | `3.276572` | `3.258841` ($\le 1/r_0$) | **`1.00544097`** | **`+0.005441`** |

- **Verdict on `F1c`:** `F1c` is **not** killed below `0.301417` by $K_1$ under *full dynamic product-level shrinking* ($D_{\mathrm{shrunk}}(K_1) = \operatorname{TH}(\overline{K_1}) \cap \{r_0 m(I)^T y \le 1\ \forall I\in\operatorname{IS}(C_7\boxtimes K_1)\}$, where `STAB`, $u=\frac{1}{9}\mathbf{1}_{81}$, and $\operatorname{TH}(C_9)\otimes\operatorname{TH}(\overline{C_9})$ with max `3.000000` all survive). **However**, $I_8$ and $y_t$ **prove** that $\overline{C_7}$-pullback shrinking + $\mathbf{1}^T y \le 9$ is **insufficient** on $K_1$: $D(K_1)$ must impose fresh product-level cuts $r_0 m(I_8)^T y \le 1$.

---

## 3. Part C — Two Genuinely Non-Matrix Graph Functionals (12-Graph Screen)

1. **Functional 1 — Tao's 3-Tensor Slice Rank $\operatorname{SR}_3^{\mathbb{F}_2}(G)$:**  
   $$\operatorname{SR}_3^{\mathbb{F}_2}(G) := \min\bigl\{\operatorname{sr}_{\mathbb{F}_2}(T) : T \in \mathbb{F}_2^{n^3},\ T_{iii}=1,\ T_{ijk}=0 \text{ if } \{i,j,k\}\notin\mathrm{Clique}(G)\bigr\}.$$
   Satisfies $\alpha(G) \le \operatorname{SR}_3^{\mathbb{F}_2}(G) \le \operatorname{minrk}_{\mathbb{F}_2}(G) \le \bar{\chi}(G)$. Exhaustive checks (zero gaps): `C_5` (`121` unordered `(1,1,0)` pairs, `0` hits → `= 3`), `Cbar_7` (`1,093` pairs, `0` hits → `= 3`, beating `χ̄ = 4`), `Cbar_9 = H_1` (exact filtered `1` pair → `= 3`), **`C_7`** (`135,800` `(2,1,0)` triples + `2,871/2,871` clique-diff-filtered `(1,1,1)` triples, `0` hits → **`= 4`**). **Verdict: `REFUTED`** (fails Gate 1: `4 > 3.317667`, equals `minrk` on every exact instance, and lacks universal $\otimes$-submultiplicativity).
2. **Functional 2 — Strassen 3-Tensor $\mathrm{SL}_n(\mathbb{C})^3$ Scaling Capacity $F_{(1/3,1/3,1/3)}(T_G)$:**  
   Audited with backward-error $\eta_{\mathrm{err}}$ and `cap_ratio` (Chunk 1–2 soundness standard). Uniform clique-3 tensors stay full-capacity semistable (`C_5: 5.0 [cap=0.4558]`, `C_7: 7.0 [0.4522]`, `Cbar_7: 7.0 [0.2403]`, `P_6: 6.0 [0.2918]`, `H_1: 9.0 [0.1944]`; `K_2` has rank-1 core `= 1.0`). Explicit binary cubic $W_3(x,y) = (x+iy)^2(x-y)$ satisfies $T_{000}=T_{111}=1$, transforms to $u^2 v$ (`err < 1e-13`), collapses to `cap_ratio = 9.93e-7`, and proves **$F_{1/3}(K_2) = 2^{h(1/3)} = 1.889882 < 2$** — planting $W_3$ on disjoint edges yields certified $\mathrm{SL}_n^3$ nullcones (`C_5: 4.7798`, `P_6: 5.6696`, `C_7: 6.6696`, `Cbar_7: 6.6696`, `H_1: 8.5595`). Clique-cover rank-1 gives `4.0` on $C_7$, and diagonal slice $M_{ij} = T(i,j,j)$ locks all 3 flattening ranks $\ge \operatorname{minrk}_{\mathbb{F}}(G) = 4$. **Verdict: `NO WITNESS < 4.0 ON C_7`** (fails Gate 1).

| Graph | $n$ | $\alpha$ | $\vartheta$ | `SR_3^{F_2}` (Func. 1) | `F_{1/3}` uniform $T_G$ | `F_{1/3}` $W_3$-planted | `F_{1/3}` cc rank-1 | Flat `minrk` floor |
|---|---:|---:|---:|---|---:|---:|---:|---:|
| `K_2` | `2` | `1` | `1.000000` | `1` (exact) | `1.0` | `1.889882` | `1.0` | `1` |
| `C_5` | `5` | `2` | `2.236068` | **`3` (exact)** | `5.0` | `4.779763` | `3.0` | `3` |
| `C_7` | `7` | `3` | `3.317667` | **`4` (exact, FAIL)** | `7.0` | `6.669645` | `4.0` | `4` |
| `Cbar_7` | `7` | `2` | `2.109916` | **`3` (exact)** | `7.0` | `6.669645` | `4.0` | `3` |
| `C_5^2` | `25` | `5` | `5.000000` | `[5, 8]` | `25.0` | `23.898816` | `8.0` | `6` |
| `C_7^2` | `49` | `10` | `11.006916` | `[10, 16]` | `49.0` | `44.484162` | `16.0` | `10` |
| `C_7⊠Cbar_7` | `49` | `7` | `7.000000` | `[7, 12]` | `49.0` | `44.484162` | `12.0` | `7` |
| `Cbar_9` | `9` | `2` | `2.064178` | **`3` (exact)** | `9.0` | `8.559526` | `3.0` | `3` |
| `C_13` | `13` | `6` | `6.404177` | `[6, 7]` | `13.0` | `12.339289` | `7.0` | `7` |
| `P_6` | `6` | `3` | `3.000000` | `3` (exact) | `6.0` | `5.669645` | `3.0` | `3` |
| `H_1` | `9` | `2` | `2.064178` | **`3` (exact)** | `9.0` | `8.559526` | `3.0` | `3` |
| `K_1` | `81` | `9` | `9.000000` | `[9, 14]` | `81.0` | `73.265490` | `14.0` | `9` |

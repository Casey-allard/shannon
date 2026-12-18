# Cycle 7 Algebra Report (World 1) — Algebraic Varieties, Kempf–Ness Locks, and Non-Circulant Compression of Clique-Supported $k$-Tensors

**Author:** `@inventor-algebra` (`World 1` Lead)  
**Verification Script:** [`verify_cycle7_algebra.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle7/algebra/verify_cycle7_algebra.py) (`35.81s`, `1T`, `2 GiB`, `-B -u -W error`, exit `0`, zero warnings, zero `__pycache__`)  
**Results JSON:** [`cycle7_algebra_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle7/algebra/cycle7_algebra_results.json)  
**Coder Probe Cross-Check:** [`probe_clique_tensor_sr.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle7/coder/probe_clique_tensor_sr.py), [`probe_clique_tensor_sr_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle7/coder/probe_clique_tensor_sr_results.json)

---

## Executive Summary & Honest Verdict

World 1 stepped from $2$-tensors (closed inside $\mathcal{COP}_n$ by `Thm B6.3`) into **clique-supported $k$-tensors** $T_G \in \mathbb{C}^{V(G)^{\otimes k}}$ ($k = 3, 4$) obeying $T_G(x, \dots, x) = 1$, $T_G|_{\text{non-cliques}} \equiv 0$, $T_{G \boxtimes H} = T_G \otimes T_H$, and $\Theta(G) \le \widetilde{\mathrm{sr}}(T_G)$:

1. **Exact Fourier Varieties & Odd-Cycle Kempf–Ness Lock (`Thm A7.1`):**
   - For circulant clique $3$-tensors on triangle-free $C_m$ ($m \ge 4$), $\widehat{T}_{C_m}(a,b,c) = m\mathbf{1}_{a+b+c\equiv 0}\big(1 + 2\sum_{j=1}^3 \alpha_j \cos\frac{2\pi k_j}{m} + 2\sum_{j=1}^3 \beta_j \sin\frac{2\pi k_j}{m}\big)$. Because $\widehat{T}$ sits on $\{a+b+c\equiv 0\}$, all three reduced density matrices $\rho_1, \rho_2, \rho_3$ are **strictly diagonal** in the DFT basis.
   - **Odd-Cycle Parity & Kempf–Ness Lock:** If $T(y,y,y+1) = T(y+1,y,y+1) \ne 0$ around an odd cycle $C_m$ ($m \in \{5, 7\}$), the triangle-free 2-term kernel constraint forces $\beta_{y+m} = (-1)^m\beta_y = -\beta_y \implies \beta = 0$, locking all three flattening ranks at $(m, m, m)$. Whenever $\operatorname{supp}(\widehat{T})$ admits a doubly-stochastic 3-matching, diagonal Kempf–Ness scaling reaches $\rho_1 = \rho_2 = \rho_3 = \frac{1}{m}I_m$ (`CVZ_sym_lock = 5.0000` on $C_5$, `7.0000` on $C_7$), locking $\widetilde{\mathrm{sr}}(T_{C_m}) = m$.
   - Across symmetric, asymmetric (`83` varieties on $C_5$, `191` on $C_7$), chiral (`203` on $C_5$, `278` on $C_7$), and symmetric $4$-tensor varieties, the minimum Sawin–Tao bound is **exclusively** achieved by 1-mode factored Haemers matrices: **`3.0000`** (`C5`, `|supp|=15/25`, $\alpha_1 = 0.618034$) and **`5.0000`** (`C7`, `|supp|=35/49`, $\alpha_1 = 0.554958$), while symmetric $4$-tensors stop at `4.0000` (`C5`, `|S|=52`) and `6.0000` (`C7`, `|S|=186`).
2. **1-Mode Factored Equivalence & Non-Circulant `(r, r, r)` Compression (`Thm A7.2`):**
   - For any 1-mode factored $T(x,y,z) = M_{x,y}\delta_{y,z}$ with Haemers matrix $M$ of rank $r$, Schur–Horn / concavity forces $H(\rho_1) \le H(\rho_2) = H(\rho_3)$ for ALL $(A_1, A_2, A_3)$, while whitening $\rho_1$ hits $\log_2 r$, proving $\widetilde{\mathrm{sr}}(M_{x,y}\delta_{y,z}) = \operatorname{rank}(M) \ge \operatorname{minrk}_{\mathbb{C}}(G)$ (`3` on $C_5$, `5` circulant on $C_7$; CVZ equilateral `(3*5*5)^{1/3} = 4.217163`, `(5*7*7)^{1/3} = 6.257325`).
   - Dropping translation invariance (`6m` directed edge weights) compresses $T_{C_5}$ to **`(3, 3, 3)`** (`5/5` converged, `tail = 1.63e-11`, `rec_err = 5.29e-06`) and $T_{C_7}$ to **`(4, 4, 4)`** (`3/5` converged, `tail = 6.49e-11`, `rec_err = 2.70e-06`, matching non-circulant $\operatorname{minrk}_{\mathbb{R}}(C_7) = 4$). Yet **every** compressed tensor stays locked at **`CVZ = 3.000000, ST = 3.000000 (|supp|=3)`** on $C_5$ and **`CVZ = 4.000000, ST = 4.000000 (|supp|=6)`** on $C_7$.
3. **Unconditional 1-Copy Clique 3-Tensor Floor & Honest Gate Verdict (`Thm A7.3`):**
   - We prove **unconditionally** that EVERY clique-supported $3$-tensor over $\mathbb{C}$ obeys $\mathrm{sr}(T_{C_5}) \ge 3$ and $\mathrm{sr}(T_{C_7}) \ge 4$. Conversely, $\overline{C_7}$'s 7 triangles give a 3-clique cover tensor `{0,2,4}, {1,3,5}, {6}` with exact `CVZ = 3.000000 > 2.109916` (`G2` PASS, `G1` PASS `3 >= sqrt(5)`, `G3` PASS, `G4` FAIL `4 >= 3.317667`). **1-copy clique-supported $k$-tensors ($k=3,4$) are cleanly CLOSED for beating `< 3.317667`.**

---

## 1. Exact Fourier Varieties & Odd-Cycle Kempf–Ness Lock (`Thm A7.1`)

On $C_m$ ($m \ge 4$, triangle-free), every clique of size $\le 3$ has at most $2$ vertices. Parameterizing circulant clique $3$-tensors by $T(x, x, x) = 1$ and $T(x\pm 1, x, x) = \alpha_1 \pm i\beta_1$, $T(x, x\pm 1, x) = \alpha_2 \pm i\beta_2$, $T(x, x, x\pm 1) = \alpha_3 \pm i\beta_3$ gives:
$$\widehat{T}_{C_m}(a, b, c) = m\,\mathbf{1}_{a+b+c \equiv 0 \pmod m}\Big(1 + 2\sum_{j=1}^3 \alpha_j \cos\tfrac{2\pi k_j}{m} + 2\sum_{j=1}^3 \beta_j \sin\tfrac{2\pi k_j}{m}\Big), \quad (k_1, k_2, k_3) = (a, b, c).$$
Similarly, symmetric clique $4$-tensors (`c_1` on $(x,x,x,y)$ edges, `c_2` on $(x,x,y,y)$ edges) have DFT on $a+b+c+d \equiv 0$:
$$\widehat{T}_{C_m}^{(4)}(a,b,c,d) = m\,\mathbf{1}_{a+b+c+d \equiv 0}\Big(1 + 2c_1\sum_{j=1}^4 \cos\tfrac{2\pi k_j}{m} + 2c_2\big(\cos\tfrac{2\pi(a+b)}{m} + \cos\tfrac{2\pi(a+c)}{m} + \cos\tfrac{2\pi(a+d)}{m}\big)\Big).$$

### Theorem A7.1 (Odd-Cycle Parity & Diagonal Kempf–Ness Lock)
1. **Kernel Parity Lock:** If $T(y, y, y+1) = T(y+1, y, y+1) \ne 0$ for all $y \in \mathbb{Z}/m\mathbb{Z}$ ($m$ odd), then any vector $\beta \in \ker(T_{(1)})$ evaluated at $(y, y+1)$ yields $\beta_y T(y,y,y+1) + \beta_{y+1} T(y+1,y,y+1) = 0$ (no third vertex forms a triangle with $\{y, y+1\}$), forcing $\beta_{y+m} = (-1)^m \beta_y = -\beta_y \implies \beta = 0$. Hence all symmetric nonzero clique $3$-tensors on $C_5, C_7$ have flattening ranks $(m, m, m)$.
2. **Diagonal Kempf–Ness Lock:** On $\{a+b+c \equiv 0\}$, $\rho_1(a, a') = \sum_{b, c} \widehat{T}(a,b,c)\overline{\widehat{T}(a',b,c)} = 0$ for $a \neq a'$. Whenever $\operatorname{supp}(\widehat{T})$ admits a doubly-stochastic 3-matching (`linprog` HiGHS certificate), Sawin–Tao $= m$ and diagonal scaling hits $\rho_1 = \rho_2 = \rho_3 = \frac{1}{m}I_m$, locking $\widetilde{\mathrm{sr}}(T_{C_m}) = m$.

| Graph | Sym 3T `ST_DFT` (`\|S\|`) | Asym 3T `ST_DFT` (`\|S\|`, $\vec{\alpha}$) | Chiral 3T `ST_DFT` (`\|S\|`) | Sym 4T `ST_DFT` (`\|S\|`) | `CVZ` Sym Lock |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **`C5`** | `5.0000` (`19/25`) | **`3.0000`** (`15/25`, `[0.6180, 0, 0]`) | `3.0000` (`15/25`, `203` var.) | `4.0000` (`52/125`) | **`5.0000`** |
| **`C7`** | `7.0000` (`37/49`) | **`5.0000`** (`35/49`, `[0.5550, 0, 0]`) | `5.0000` (`35/49`, `278` var.) | `6.0000` (`186/343`) | **`7.0000`** |

*(Matches `@lab-coder`'s [`probe_clique_tensor_sr_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle7/coder/probe_clique_tensor_sr_results.json) exact `asym=3.0` on `C5` and `asym=5.0` on `C7`.)*

---

## 2. 1-Mode Factored Equivalence & Non-Circulant `(r, r, r)` Compression (`Thm A7.2`)

### Theorem A7.2 (Exact Asymptotic Slice Rank of $M_{xy}\delta_{yz}$ & Non-Circulant Compression)
1. **1-Mode Factored Exact Law:** If $T(x, y, z) = M_{x, y} \delta_{y, z}$ where $M = A B$ ($A \in \mathbb{C}^{m \times r}, B \in \mathbb{C}^{r \times m}$) is a rank-$r$ Haemers fitting matrix, then for ANY $(A_1, A_2, A_3)$, $\rho_1$ is a convex mixture of rank-$1$ states on the support of $\rho_2 = \rho_3$, so $H(\rho_1) \le H(\rho_2) = H(\rho_3)$ by Schur–Horn concavity, while whitening $\rho_1 = \frac{1}{r} I_r$ attains $H(\rho_1) = \log_2 r$. Thus $\widetilde{\mathrm{sr}}(M_{x,y}\delta_{y,z}) = \min_{\theta \in \Delta_2} F^\theta = \operatorname{rank}(M)$ (`C5`: ranks `[3,5,5]`, `CVZ_eq = 4.217163 = (3*5*5)^{1/3}`; `C7`: ranks `[5,7,7]`, `CVZ_eq = 6.257325 = (5*7*7)^{1/3}`).
2. **Non-Circulant Flattening Compression:** Allowing $6m$ independent directed edge weights breaks the odd-cycle parity lock, compressing $T_{C_5}$ to `(3, 3, 3)` and $T_{C_7}$ to `(4, 4, 4)` (matching non-circulant Haemers ranks $\operatorname{minrk}_{\mathbb{R}}(C_7) = 4$ and $\operatorname{minrk}_{\mathbb{R}}(C_5^{\boxtimes 2}) = 8$). However, every compressed tensor remains locked at $\operatorname{minrk}$ under both `CVZ` and $GL_r(\mathbb{R})$-sparsified Sawin–Tao:

| Graph -> Target | Converged | Best Tail $\sigma_{>r}^2$ | Max `rec_err` | `CVZ F^{(1/3,1/3,1/3)}` Range | `GL_r(R)` `ST` (`min \|supp\|`) | Haemers Non-Circ `minrk` Check |
| :--- | :---: | :---: | :---: | :---: | :---: | :--- |
| **`C5 -> 3x3x3`** | `5 / 5` | `1.63e-11` | `5.29e-06` | **`[3.000000, 3.000000]`** | **`3.000000`** (`3 / 27`) | `C5_sq`: `rk7=1.00`, `rk8=9.92e-10` |
| **`C7 -> 4x4x4`** | `3 / 5` | `6.49e-11` | `2.70e-06` | **`[4.000000, 4.000000]`** | **`4.000000`** (`6 / 64`) | `C7`: `rk3=2.40e-03`, `rk4=4.34e-12` |

---

## 3. Unconditional Slice-Rank Floor, Calibration, & Honest Gate Audit (`Thm A7.3`)

### Theorem A7.3 (Unconditional 1-Copy Clique 3-Tensor Floor & $\overline{C_7}$ Separation)
For **every** clique-supported $3$-tensor $T_{C_m}$ over $\mathbb{C}$ (arbitrary non-circulant, asymmetric, or chiral complex edge weights), $\mathrm{sr}(T_{C_5}) \ge 3$ and $\mathrm{sr}(T_{C_7}) \ge 4$.
- *Proof:* Let $(R_1, R_2, R_3)$ be any slice decomposition of $T_{C_m}$. If any $R_j = 0$, contracting mode $j$ with $\mathbf{1}$ yields a Haemers fitting matrix of $C_m$ of rank $\le \sum_{i\neq j} R_i$, forcing $\ge \operatorname{minrk}_{\mathbb{C}}(C_m)$ (`3` on $C_5$, `4` on $C_7$). If $R_1, R_2, R_3 \ge 1$ on $C_7$ with $R_3 = 1$ (say slice vector $w$), $\ker(w^\top)$ contains a vector $c$ supported on $\ge 6$ vertices (induced $P_6$ has $\alpha(P_6) = \operatorname{minrk}(P_6) = 3$), forcing $R_1 + R_2 \ge 3 \implies R_1 + R_2 + R_3 \ge 4$ (and if $R_3 \ge 2$, $R_1 + R_2 \ge 2 \implies R_1 + R_2 + R_3 \ge 4$). $\square$

### Soundness Calibration & Charter Gate Scorecard (`G1`–`G4`)

- **Calibration Controls (All Exact):** `K2`: `ST=1.000000, CVZ=1.000000`; `K3`: `ST=1.000000, CVZ=1.000000`; `K1+K2`: `ST=2.000000, CVZ=2.000000`; `W`-state: `CVZ=1.889882`; `C7_compl` 3-clique cover `{0,2,4}, {1,3,5}, {6}`: `CVZ = 3.000000 > 2.109916`.

| Mechanism (World 1) | `G1` ($C_5 \ge \sqrt{5}$) | `G2` ($C_7 \cdot \overline{C_7} \ge 7$) | `G3` ($\boxtimes$-Submult) | `G4` ($< 3.3176672074$) | Verdict |
| :--- | :---: | :---: | :---: | :---: | :--- |
| **Symmetric / Chiral DFT 3T & 4T** | **PASS** (`3.0..5.0`) | **PASS** (`>= 7`) | **PASS** ($T_{G\boxtimes H}=T_G\otimes T_H$) | **FAIL (`CLOSED`)** (`C7 >= 5.0`, `CVZ_sym = 7.0`) | Locked by odd-cycle parity & Kempf–Ness |
| **Non-Circ `(r,r,r)` / Clique 3T (`Thm A7.2-A7.3`)** | **PASS** (`3.000000`) | **PASS** (`4 * 3 = 12 >= 7`, `C7c=3 > 2.11`) | **PASS** (`T_G otimes T_H`) | **FAIL (`CLOSED`)** (`C7 = 4.000000`, $\mathrm{sr} \ge 4$) | Sealed at $\ge \operatorname{minrk}(C_7) = 4$ (and `>= 3.5` on powers) |

---

## 4. Cycle 8 Mutations & Cross-Pollination Bridges

Because `Thm A7.1–A7.3` cleanly close 1-copy clique-supported $k$-tensors ($k=3, 4$) at $\operatorname{minrk}(C_7) \ge 4$ (`C5 = 3 > sqrt(5)`), World 1 must pivot away from 1-copy diagonal-$1$ clique tensors toward:
1. **Mutation 1 (For `@inventor-banach` — Non-Linear / Lovász-Handle-Coupled $k$-Tensors & Strassen Laser Subtensors):** Instead of diagonal $T(x,x,x)=1$, test tensors built from Lovász umbrella vectors $u_x \in \mathbb{R}^5$ (`u_x \cdot u_y = 0` on non-edges) coupled with handle $c$ ($T = \sum_{x} u_x \otimes u_x \otimes (c \cdot u_x)^{-1}$ or bipartite **matrix-multiplication / coppersmith–winograd** decompositions inside $C_7^{\boxtimes 2}$) whose $k$-tensor functional evaluates to $\vartheta_7$ at baseline rather than discrete $\operatorname{minrk}(C_7) = 4$.
2. **Mutation 2 (Bridge to `@inventor-packing` World 2 & `@inventor-sift` World 3):** Use `@lab-coder`'s [`probe_sparse_bohr_and_chain_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle7/coder/probe_sparse_bohr_and_chain_results.json) finding — root slice Gram $G^{(1)}$ has full `rnk=7` (`sum/Tr = 6.1047` on `C7_p5`) while `wt=4` Bohr balls already hit `th7^4 = 121.1522` — to redirect Cycle 8 algebraic invariants onto **multi-depth recursive $\Lambda$-Gram polynomial inequalities** (World 2) and **$\mathcal{Q}_n$-coupled Bohr rank-$r$ affine restrictions** (World 3).

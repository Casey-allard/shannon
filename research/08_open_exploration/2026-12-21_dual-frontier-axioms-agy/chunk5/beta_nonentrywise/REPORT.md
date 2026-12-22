# Team `Beta-NonEntrywise-Operators` — Chunk 5 Report

**Program:** Beta (Pivot from Entrywise Hadamard Powers to Non-Entrywise, Orbit-Coupling Cones)  
**Deliverables:** [script.py](script.py) (`4.31 s`, Python 3.15, exit `0`, **zero warnings under `-B -W error`**) · [results.json](results.json)  
**Constants:** $s = 2\cos(\pi/7) = 1.801937735805$, $\vartheta(C_5) = \sqrt{5} = 2.236068$, $\vartheta(\overline{C_7}) = 2.109916$, $\vartheta(C_7) = 3.317667$, $\vartheta(C_7)^2 = 11.006916$, $\vartheta(G_{27}) = 9.000000$, $\alpha(C_7^{\boxtimes 2}) = 10$.

---

## Executive Summary

| Phase / Candidate | Tag | Verdict & Core Certified Result |
|---|---|---|
| **Phase 1: $W_* = 10(I_{49} + A_{C_7^{\boxtimes 2}}) - J_{49}$** | **`PROVED`** | Exact 2-line Motzkin–Straus proof: $W_* \in \mathcal{COP}_{49}$ with exact minimum $M^* = 10$ (MILP 10-IS $S_{10}$ has 4 outside vertices with deg `1` into $S_{10}$; `M=9.99` ray gives `-1.0998e-7 < 0`). Achieves $\langle W_*, X_*^{(2)}\rangle = 10 - \vartheta(C_7)^2 = -1.006915699018 < 0$, proving **both** $X_*^{(2)} \notin \mathcal{CP}_{49}$ and $W_* \in \mathcal{COP}_{49} \setminus (\mathcal{PSD}_{49} + \mathcal{NN}_{49})$. |
| **Phase 1: Parrilo $\mathcal{K}_{49}^{(1)}$ Certificate $W_{\mathcal{K}^{(1)}}$** | **`PROVED` (SOS)** / **`EXACT_NUMERICAL`** | $D_4$-block-reduced (`[10,6,6,3,12]`, `181` vars, `9` pair + `63` triple rows) gives $\vartheta^{(1)}(C_7^{\boxtimes 2}) = 10.269086$ (`CLARABEL=10.2690862182`, `SCS=10.2690864360`, `diff=2.18e-7`; sanity: `C_5=2.000000`, `C_7=3.000000`). **Solver-independent strict Cholesky** (`min_blk_eig = +1.000e-6 > 0`) + **all `1,177` polynomial coefficients `>= +2.616e-4 > 0`** certifies $W_{\mathcal{K}^{(1)}} = 10.27 I_{49} + 11.183 A_{C_7^{\boxtimes 2}} - J_{49} \in \mathcal{K}_{49}^{(1)} \setminus (\mathcal{PSD}_{49}+\mathcal{NN}_{49})$ with $\langle W_{\mathcal{K}^{(1)}}, X_*^{(2)}\rangle = -0.736915699018 < 0$. Moreover, $W_* \notin \mathcal{K}_{49}^{(1)}$ (`slack = -0.077132` in both solvers). |
| **Phase 2.1: $\mathcal{R}_n = \{Y^2 : Y \in \mathbb{S}^n, Y \ge 0\}$ & $\mathcal{R}_n^{(p)}$** | **`PROVED` / `REFUTED`** | **Exact identity:** $\operatorname{conv}(\mathcal{R}_n) = \mathcal{CP}_n$, hence $\phi_{\mathcal{R}}(G) = \alpha(G)$ for **all** $G$ (and likewise for all even $\mathcal{R}_n^{(2m)}$). Exhaustive symmetry sign tests find `0` valid $Y \ge 0$ on all 5 benchmarks. For $p=3$, exhaustive $P_5$-absence check proves $\phi_{\mathcal{R}^{(3)}}(C_5)=2$, $\phi_{\mathcal{R}^{(3)}}(C_7)=3$, $\phi_{\mathcal{R}^{(3)}}(\overline{C_7})=2$. Fails Gate 2 (`C_5=2<\sqrt{5}`) & Gate 1 (`C_5^2=5>4`). |
| **Phase 2.2: `DNN`-SE$_2$, `Bose-PPT`, & `DNN`-BSE$_2$** | **`PROVED` / `REFUTED`** | **Exact collapse:** `DNN-SE_2(n) = DNN_n` ($\rho_{ij,kl} = X_{ik}X_{jl}/\operatorname{tr}(X)$); `DNN-Bose-PPT-SE_2` accepts **every** abelian-group-invariant $X \in \mathcal{DNN}_{|G|}$ ($\rho_{ij,kl} = X_{i+j,k+l}/|G|$). Full $S_4$-symmetric **`DNN-BSE_2`**: `C_5=2.044706`, `Cbar_7=2.033249`, `C_7=3.092234` (`CLARABEL`/`SCS` `diff <= 4.75e-9`), **`C_5^2 = 5.000000`** (exact sandwich $\alpha=\vartheta=5$; SDP `4.999981`), `C_7·Cbar_7 = 6.287282 < 7`. Fails Gate 2, submultiplicativity, & Complement Duality. |
| **Phase 2.3: Operator-Space / Factorization Norms** | **`PROVED` / `REFUTED`** | Every norm with $\|vv^T\| \le 1$ (unit $v \ge 0$) contains $\mathcal{CP}_n \cap \{\operatorname{tr}=1\}$; every unitarily invariant norm satisfies $\|X\| \le \operatorname{tr}(X)=1$ on all of $\mathcal{PSD}_n$. For regular $X \in \mathcal{DNN}_n$, $\|X\|_{2\to 1} = \langle J, X\rangle / \sqrt{n} \le \sqrt{\alpha} \iff \langle J, X\rangle \le \sqrt{n\alpha}$ (strictly weaker than $\vartheta$). Prior Buckets 4, 15, 29, 33 close $\gamma_2$, Paulsen, Haagerup, Kosaki, and $\|A\|_{p\to q}$ fitting norms. |
| **Phase 2.4: Matrix-Monotone $\mathcal{M}_n^{(r)}$ & Entropy** | **`PROVED` / `REFUTED`** | $\mathcal{M}_n^{(r)} = \{X \in \mathcal{DNN}_n : X^r \ge 0\}$ **kills $X_*^{(2)}$** for all $r \in (0,1)$ (e.g., `r=0.5: -0.01304`, `r=0.9: -0.00098`), unlike $\mathcal{H}_n^{(\alpha)}$! However, for every even root $r=1/(2m)$, $\operatorname{conv}(\mathcal{M}_n^{(1/2m)}) = \mathcal{CP}_n$ ($\phi = \alpha$), and every $\mathcal{M}_n^{(r)} \subseteq \mathcal{PSD}_n$ is primal $\otimes$-closed — triggering Chunk 2 Thm 1 (dual NOT $\otimes$-closed) & Bucket 38 (Sub-PSD Sandwich Kill). For $r=1.5 \in (1,2)$, `X^r >= 0` kills `Cbar_7` (`-0.00067`) while keeping `C_5, C_7, X_*^{(2)}, G_27` strictly positive, breaking Complement Duality. |

---

## 1. Phase 1 — Exact Anatomy & Separating Copositive Certificates for $X_*^{(2)}$

Chunk 4's explicit $B_2$-symmetric witness $X_*^{(2)} \in \mathcal{DNN}_{49}$ (over $\mathbb{Q}(2\cos(\pi/7))$, `tr = 1`, `X_E = 0`, `<J, X_*^{(2)}> = vartheta(C_7)^2 = 11.0069156990`, `rank = 17/49`, distinct nonzero eigenvalues `0.2246309326` mult `1`, `0.0623303814` mult `8`, `0.0345907520` mult `8`) lies in $\bigcap_{\alpha \ge 1} \mathcal{H}_{49}^{(\alpha)}$ and serves as an instant kill screen.

### 1.1 Exact Motzkin–Straus Proof of $X_*^{(2)} \notin \mathcal{CP}_{49}$ (`PROVED`)
By Motzkin–Straus (1965) applied to $\overline{C_7^{\boxtimes 2}}$ ($\omega(\overline{C_7^{\boxtimes 2}}) = \alpha(C_7^{\boxtimes 2}) = 10$, confirmed by MILP):
$$\min_{x \in \Delta_{48}} x^T \bigl(I_{49} + A_{C_7^{\boxtimes 2}}\bigr) x = 1 - \max_{x \in \Delta_{48}} x^T A_{\overline{C_7^{\boxtimes 2}}} x = \frac{1}{10}.$$
Hence
$$W_* := 10\bigl(I_{49} + A_{C_7^{\boxtimes 2}}\bigr) - J_{49} \in \mathcal{COP}_{49}$$
with:
- **Exact separation:** $\langle W_*, X_*^{(2)}\rangle = 10 \operatorname{tr}(X_*^{(2)}) + 0 - \langle J_{49}, X_*^{(2)}\rangle = 10 - \vartheta(C_7)^2 = -1.006915699018 < 0$, proving $X_*^{(2)} \notin \mathcal{CP}_{49}$.
- **Exact exceptionality:** Because $X_*^{(2)} \in \mathcal{DNN}_{49} = (\mathcal{PSD}_{49} + \mathcal{NN}_{49})^*$, $\langle W_*, X_*^{(2)}\rangle < 0$ simultaneously proves $W_* \in \mathcal{COP}_{49} \setminus (\mathcal{PSD}_{49} + \mathcal{NN}_{49})$.
- **Exact minimum edge weight $M^* = 10$:** The MILP 10-IS $S_{10}$ has **4** outside vertices (e.g. `v = 14`) with exactly **1** neighbor in $S_{10}$. Taking $x_\varepsilon = \frac{1-\varepsilon}{10}\mathbf{1}_{S_{10}} + \varepsilon e_v$ yields $x_\varepsilon^T (10 I + M A - J) x_\varepsilon = \varepsilon\bigl(\frac{M}{5} - 2\bigr) + O(\varepsilon^2)$, which is negative for any $M < 10$ (checked at `M = 9.99, eps = 1e-4`: `-1.099800e-07 < 0`).

### 1.2 Exact $D_4$-Reduced Parrilo $\mathcal{K}_{49}^{(1)}$ Verification (`PROVED` SOS cert / `EXACT_NUMERICAL`)
Using translation invariance $P^{(i)}_{jk} = P_{j-i, k-i}$ and the order-8 stabilizer $D_4$ of `(0,0)` in $B_2$, $P \in \mathbb{S}_+^{49}$ splits into 5 blocks `[10, 6, 6, 3, 12]` (`181` orbit vars, `1` diag + `9` pair + `63` triple inequalities representing all `1,177` monomials):
- **Sanity checks:** $\vartheta^{(1)}(C_5) = 2.0000000000$ (`optimal`), $\vartheta^{(1)}(C_7) = 3.0000000001$ (`optimal`).
- **$\vartheta^{(1)}(C_7^{\boxtimes 2})$:** `CLARABEL = 10.2690862182` (`y = 11.183137`, `optimal_inaccurate`), `SCS = 10.2690864360` (`y = 11.183137`, `optimal`), `diff = 2.18e-07` — only `+0.009803` above Bucket 27's Terwilliger $\vartheta_3(C_7^{\boxtimes 2}) = 10.259283$!
- **Solver-independent SOS certificate:** At `lam = 10.27, y = 11.183` (shifted strictly positive definite with `eps_pd = 1e-6`), **all 5 `D_4` blocks pass strict `numpy.linalg.cholesky`** (`min_blk_eig = +1.000e-06`) and **all `1 + 48 + 1128 = 1177` polynomial coefficients are `>= +2.616e-04 > 0`**, certifying $W_{\mathcal{K}^{(1)}} \in \mathcal{K}_{49}^{(1)} \setminus (\mathcal{PSD}_{49}+\mathcal{NN}_{49})$ with $\langle W_{\mathcal{K}^{(1)}}, X_*^{(2)}\rangle = -0.736915699018 < 0$.
- **Strict separation of $W_*$ from $\mathcal{K}_{49}^{(1)}$:** Both `CLARABEL` and `SCS` give `max_min_slack = -0.077132` at `lam = 10, y = 10`, placing $W_* \in \mathcal{COP}_{49} \setminus \mathcal{K}_{49}^{(1)}$.

---

## 2. Phase 2 — 4-Point Screen of Non-Entrywise, Orbit-Coupling Cones

| Candidate Cone | `X_lov(C_5)` | `X_lov(Cbar_7)` | `X_lov(C_7)` | **`X_*^{(2)}`** | `X_lov(G_27)` | $\otimes$-closure (P / D) | Bucket / Gate Verdict |
|---|---:|---:|---:|---:|---:|:---:|---|
| **1. $\mathcal{R}_n = \{Y^2 : Y \ge 0\}$** | `0/4` (`-0.03638`) | `0/8` (`-0.03000`) | `0/8` (`-0.03367`) | **`0/4` (`-0.01182`)** | `0/2` (`-0.01565`) | P: YES / D: **NO** | **REFUTED (`PROVED`):** $\operatorname{conv}(\mathcal{R}_n) = \mathcal{CP}_n \implies \phi = \alpha$ |
| **1b. $\mathcal{R}_n^{(3)}$ (`Y^3`, $Y \in \mathcal{DNN}_n$)** | $\phi = 2$ | $\phi = 2$ | $\phi = 3$ | (kills) | — | P: YES / D: **NO** | **REFUTED (`PROVED`):** `C_5=2<\sqrt{5}`, `dist4_P5=0` on `C_5, C_7, Cbar_7` |
| **2a. `DNN-SE_2` (swap+PPT)** | IN | IN | IN | **IN** | IN | P: YES / D: **NO** | **COLLAPSE (`PROVED`):** `= DNN_n` via $X \otimes X$ |
| **2b. `DNN-Bose-PPT-SE_2`** | IN | IN | IN | **IN** | — | P: YES / D: **NO** | **COLLAPSE (`PROVED`):** $\rho_{ij,kl} = X_{i+j,k+l}/|G|$ |
| **2c. `DNN-BSE_2` (full $S_4$)** | `2.04471` | `2.03325` | `3.09223` | (primal $\subset \mathcal{PSD}$) | — | P: YES / D: **NO** | **REFUTED (`EXACT_NUMERICAL`):** `C_5<\sqrt{5}`, `C_5^2=5>4.181`, `C_7·Cbar_7=6.287<7` |
| **3. Operator-space norms** | vacuous | vacuous | vacuous | vacuous | vacuous | — | **REFUTED (`PROVED`):** convexity + Buckets 4, 15, 29, 33 |
| **4a. $\mathcal{M}_n^{(r)}$, $r \in (0,1)$** | `r=0.5:-0.03638` | `r=0.5:-0.03726` | `r=0.5:-0.03367` | **`r=0.5:-0.01304`** | `r=0.5:-0.01565` | P: YES / D: **NO** | **REFUTED (`PROVED`):** $\subset \mathcal{PSD}_n$ (Thm 1 + B38); `1/(2m)` gives $\alpha$ |
| **4b. $\mathcal{M}_n^{(1.5)}$ (`X^1.5>=0`)** | `+0.01279` | **`-0.00067`** | `+0.01189` | **`+0.00096`** | `+0.00301` | P: YES / D: **NO** | **REFUTED:** breaks `Cbar_7`, leaves `C_7=\vartheta`, kills Comp. Duality |

### Key Analytic Proofs (`PROVED`)
1. **$\operatorname{conv}(\mathcal{R}_n) = \mathcal{CP}_n$ and $\phi_{\mathcal{R}^{(2m)}}(G) = \alpha(G)$:** If $Y \in \mathbb{S}^n, Y \ge 0$, then $Y^2 = YY^T = \sum_k y_k y_k^T \in \mathcal{CP}_n$; conversely every $vv^T$ ($v \ge 0, v \ne 0$) equals $(vv^T/\|v\|_2)^2 \in \mathcal{R}_n$. For every even $p = 2m$, $Y^{2m} = (Y^m)^2 \in \mathcal{R}_n \subseteq \mathcal{CP}_n$. Hence $\operatorname{conv}(\mathcal{R}_n) = \operatorname{conv}(\mathcal{R}_n^{(2m)}) = \operatorname{conv}(\mathcal{M}_n^{(1/2m)}) = \mathcal{CP}_n$ and $\phi = \alpha(G)$ identically on every graph.
2. **$\mathcal{R}_n^{(3)}$ on $C_5, C_7, \overline{C_7}$:** For $Y \in \mathcal{DNN}_n$ with $(Y^3)_E = 0$, drop zero-diagonal vertices so $Y_{ww} > 0$. Any edge $\{u,v\} \in E(G)$ obeys $0 = (Y^3)_{uv} \ge Y_{uv} Y_{vv}^2 \implies Y_{uv}=0$, and any length-$\le 3$ path $u \cdots v$ in $H = \{(i,j): Y_{ij}>0\}$ padded with $Y_{ww} > 0$ self-loops forbids $\{u,v\} \in E(G)$. Exhaustive permutation check confirms zero length-4 $G$-edge-avoiding $P_5$'s exist in $\overline{C_5}, \overline{C_7}, C_7$, forcing every connected component of $H$ to be an independent set of $G$, hence $\phi_{\mathcal{R}^{(3)}}(C_5) = 2$, $\phi_{\mathcal{R}^{(3)}}(C_7) = 3$, $\phi_{\mathcal{R}^{(3)}}(\overline{C_7}) = 2$.
3. **`DNN-SE_2(n) = DNN_n` and `DNN-Bose-PPT-SE_2` abelian collapse:**
   - For any $X \in \mathcal{DNN}_n$ ($\operatorname{tr} X = 1$), $\rho_{ij,kl} = X_{ik} X_{jl}$ is $\ge 0$, PSD, PPT ($\rho^{T_B} = X \otimes X^T \succeq 0$), swap-symmetric, and has $\operatorname{tr}_B(\rho) = X$.
   - For any finite abelian group $\Gamma$ and $\Gamma$-invariant $X \in \mathcal{DNN}_{|\Gamma|}$ ($X_{a,b} = \frac{1}{|\Gamma|}\sum_f \lambda_f \chi_f(a-b)$), $\rho_{ij,kl} = \frac{1}{|\Gamma|} X_{i+j, k+l}$ is $\ge 0$, bosonic, PSD ($\frac{1}{|\Gamma|} S X S^T$), $\operatorname{tr}_B(\rho) = X$, and **PPT**: $\rho^{T_B} = \frac{1}{|\Gamma|}\sum_f \lambda_f |u_f \otimes \overline{u_f}\rangle\langle u_f \otimes \overline{u_f}| \succeq 0$ (`err <= 1.6e-16` on $C_5, C_7, \overline{C_7}$).
4. **Operator-space norms (`2->1`, `2->inf`, `S_p`):** Detailed values in `results.json`. Any norm with $\|vv^T\| \le 1$ (unit $v \ge 0$) is vacuous on $\mathcal{CP}_n \cap \{\operatorname{tr}=1\}$, and every unitarily invariant norm obeys $\|X\| \le \|X\|_{S_1} = \operatorname{tr}(X) = 1$ on all of $\mathcal{PSD}_n$. For regular $X \in \mathcal{DNN}_n$, $\|X\|_{2\to 1} = \|X\mathbf{1}\|_2 = \langle J, X\rangle/\sqrt{n} \le \sqrt{\alpha}$ implies only $\langle J, X\rangle \le \sqrt{n\alpha}$ (`3.162` on $C_5$, `4.583` on $C_7$, `22.136` on $C_7^{\boxtimes 2}$).
5. **Matrix-monotone $\mathcal{M}_n^{(r)}$ (`r` in `(0, 2)`):** Unlike $\mathcal{H}_n^{(\alpha)}$, $\mathcal{M}_n^{(r)}$ **kills $X_*^{(2)}$** for every $r \in (0, 1)$ (e.g., `r=0.9: -0.00098`, `r=0.5: -0.01304`). On the `D_n`-circulant slice (401×401 grid, hence `r=1.0` reports `3.310000` vs exact `3.317667`), `C_5` and `Cbar_7` collapse to `1.0` for all $r < 1$, while non-circulant CP atoms achieve $\ge \alpha(G)$. Entropy metrics: $S(X_{\mathrm{lov}}(C_7)) = 1.056418$ (`exp(S) = 2.8761 < vartheta`, driven by `rank = 3`, vacuous on rank-1 IS atoms), `X_*^(2)` gives `exp(S) = 14.1580`.

---

## 3. Structural Takeaway — Exact Escape Criterion for Chunk 6+

Every single candidate in Phase 2 (1, 2, and 4) shares a **structural death certificate**: because it is a **primal $\otimes$-closed cone satisfying $\mathcal{CP}_n \subseteq \mathcal{K}_n \subseteq \mathcal{PSD}_n$**, **Chunk 2 Theorem 1** proves its dual $\mathcal{K}_n^*$ is **NOT $\otimes$-closed** (unless $\mathcal{K}_n = \mathcal{PSD}_n$), and **Bucket 38** proves any $\phi_{\mathcal{K}}(C_7) < \vartheta(C_7)$ breaks Complement Duality $\phi(C_7)\phi(\overline{C_7}) \ge 7$.

**Therefore, to obtain a genuinely submultiplicative upper bound beating $\vartheta(C_7)$ via conic duality, the next Program Beta attack MUST abandon all subcones of $\mathcal{PSD}_n$** and target cones $\mathcal{K}_n$ that are **incomparable** with $\mathcal{PSD}_n$ (equivalently, dual cones $\mathcal{K}_n^* \subseteq \mathcal{COP}_n$ that contain non-PSD copositive matrices like $W_{\mathrm{opt}} \in \mathcal{COP}_7 \setminus \mathcal{PSD}_7$ while **excluding** some PSD matrices, and satisfy exact $\mathcal{K}_m^* \otimes \mathcal{K}_n^* \subseteq \mathcal{K}_{mn}^*$ and exclude $X_*^{(2)}$).

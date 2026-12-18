# Cycle 9 — Target A: 3-Copy $I_{33}$-Schur Audit on $C_7^{\boxtimes 3}$ (`r <= 36`) & Non-Clique Moment Ideals (`@inventor-algebra`)

**Status:** **`alert_le_36 = False`** — Using an exact **Block-Diagonal Schur-Complement Rank Theorem** on Orbit `#503` of $C_7^{\boxtimes 3}$ ($N=343, \alpha=33$), we prove unconditionally (including **non-symmetric** and **non-circulant** $343 \times 343$ matrices):
- **$\operatorname{minrk}_{\mathbb{F}_2}(C_7^{\boxtimes 3}) \ge 37 > 36$** (`0.066s`) and **$\operatorname{minrk}_{\mathbb{F}_3}(C_7^{\boxtimes 3}) \ge 37 > 36$** (`10.516s`), permanently sealing the binary/ternary $36^{1/3} = 3.301927 < \vartheta(C_7) = 3.317667$ window ($37^{1/3} = 3.332222 > \vartheta_7$), and simultaneously closing `@inventor-sift`'s `Omega_odd(6, F2)^2` blowup target (`#530`).
- **$\operatorname{minrk}_{\mathbb{F}_5}(C_7^{\boxtimes 3}) \ge 36$** and **$\operatorname{minrk}_{\mathbb{F}_7}(C_7^{\boxtimes 3}) \ge 36$** via three pairwise decoupled `d=0` blocks.
- **$\operatorname{minrk}_{\mathbb{Q}, \mathbb{R}, \mathbb{C}}(C_7^{\boxtimes 3}) \ge 35$** via exact $\mathbb{Q}$-Gröbner `[1]` on both `B1+B2` (`4v+8v`, `d=0`) and the `19`-vertex `d=1` core `W3_d1` (`81/86` universal + `5/5` $\mathbb{Q}$-Gröbner `[1]`).

**Verification Artifacts:**
- Script: [`verify_cycle9_algebra.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle9/algebra/verify_cycle9_algebra.py) (`27.42s` standalone under `1T`, `2 GiB prlimit`, `-B -u -W error`, exit `0`, zero warnings, zero `__pycache__`/`.pyc`)
- Results JSON: [`cycle9_algebra_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle9/algebra/cycle9_algebra_results.json)
- Coder Cross-Check: [`probe_c7cube_schur_and_th3.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle9/coder/probe_c7cube_schur_and_th3.py) & [`probe_c7cube_schur_and_th3_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle9/coder/probe_c7cube_schur_and_th3_results.json) (`#528`, `15.79s`, `alert_le_36 = False`)

---

## 1. Theorem A9.1 — Block-Diagonal Schur Rank & Unconditional Lower Bounds on $\operatorname{minrk}_{\mathbb{F}}(C_7^{\boxtimes 3})$

### 1.1 Block-Diagonal Schur-Complement Rank Theorem
For any $\alpha(C_7^{\boxtimes 3}) = 33$ independent set $I_{33}$, a $343 \times 343$ fitting matrix $M \in \mathbb{F}^{343 \times 343}$ has $\operatorname{rank}(M) \le 33 + d$ iff the $310 \times 310$ Schur complement on $V \setminus I_{33}$ satisfies
$$\sum_{i \in N(x) \cap N(y) \cap I_{33}} \tilde{u}_{x,i} \tilde{v}_{y,i} + \langle u_x, z_y \rangle = \delta_{x,y}$$
for all $x = y$ and non-edges $(x,y) \notin E(C_7^{\boxtimes 3})$, with $u_x, z_y \in \mathbb{F}^d$. If $B_1, \dots, B_k \subset V \setminus I_{33}$ are **pairwise decoupled** (no edges between $B_a$ and $B_b$ for $a \neq b$, and disjoint $I_{33}$-neighborhoods $C_a \cap C_b = \emptyset$), then on $(B_a, B_b)$ ($a \neq b$) the Schur constraint forces $\langle u_x, z_y \rangle = 0$. Consequently $U_B Z_B^\top = \operatorname{diag}(U_{B_1} Z_{B_1}^\top, \dots, U_{B_k} Z_{B_k}^\top)$ is **exact block-diagonal**, so:
$$d \ge \sum_{a=1}^k \operatorname{rank}(U_{B_a} Z_{B_a}^\top) \ge \sum_{a=1}^k d_{\min}(B_a).$$

### 1.2 Exact Orbit `#503` Decoupled Cores & Lower Bounds
On Orbit `#503` of $C_7^{\boxtimes 3}(33)$ (which has `9` degree-1 vertices in $V \setminus I_{33}$), we isolate four explicit vertex-minimal / decoupled cores:
- **$B_1$ (`4` vertices, $|C_1|=3$):** `[150, 164, 172, 186]` (`d=0` `INFEASIBLE` over $\mathbb{F}_{2,3,5,7}$ in `<= 0.002s` and $\mathbb{Q}$-Gröbner `[1]` in `0.044s` $\implies d_{\min}(B_1) \ge 1$ over $\mathbb{Q}, \mathbb{R}, \mathbb{C}, \mathbb{F}_{2,3,5,7}$).
- **$B_2$ (`8` vertices, $|C_2|=6$):** `[19, 31, 44, 58, 59, 63, 65, 66]` (`d=0` `INFEASIBLE` over $\mathbb{F}_{2,3,5,7}$ in `<= 0.006s` and $\mathbb{Q}$-Gröbner `[1]` in `0.073s` $\implies d_{\min}(B_2) \ge 1$).
- **$B_{3,0}$ (`25` vertices, $|C_{3,0}|=14$):** `[244, 248, ..., 288]`, decoupled from $B_1 \cup B_2$ (`d=0` `INFEASIBLE` over $\mathbb{F}_{2,3,5,7}$ in `0.007s..2.089s` $\implies d_{\min}(B_{3,0}) \ge 1$ over $\mathbb{F}_{2,3,5,7}$).
- **$B_3$ (`42` vertices, $|C_3|=20$):** `[97, 147, ..., 336]`, decoupled from $B_1 \cup B_2$ (`d=1` `INFEASIBLE` over **$\mathbb{F}_2$** in `0.066s` and over **$\mathbb{F}_3$** in `10.516s` $\implies d_{\min}(B_3) \ge 2$ over $\mathbb{F}_2, \mathbb{F}_3$).
- **$W_{3, d_1}$ (`19` vertices):** `[83, 109, ..., 264]` (`d=1` `INFEASIBLE` over $\mathbb{F}_{2,3,5,7}$ in `0.005s..1.199s`; `81/86` maximal bicliques killed by field-universal `k<=4` rank+zero propagation and all `5/5` surviving bicliques verified SymPy $\mathbb{Q}$-Gröbner `[1]` in `0.128s..2.400s` $\implies d \ge 2$ over $\mathbb{Q}, \mathbb{R}, \mathbb{C}, \mathbb{F}_{2,3,5,7}$).

| Field $\mathbb{F}$ | Witness / Proof Mechanism | Proven Lower Bound $\operatorname{minrk}_{\mathbb{F}}(C_7^{\boxtimes 3})$ | Implied Rate $\ge \mathrm{LB}^{1/3}$ | Status vs $\vartheta_7 = 3.317667$ |
| :--- | :--- | :---: | :---: | :--- |
| $\mathbb{F}_2$ | Decoupled $B_1(4)+B_2(8)+B_3(42)$: $33 + 1 + 1 + 2$ (`0.066s`) | **$\ge 37$** | **$3.332222$** | **CLOSED (`> 36`)** |
| $\mathbb{F}_3$ | Decoupled $B_1(4)+B_2(8)+B_3(42)$: $33 + 1 + 1 + 2$ (`10.516s`) | **$\ge 37$** | **$3.332222$** | **CLOSED (`> 36`)** |
| $\mathbb{F}_5, \mathbb{F}_7$ | Decoupled $B_1(4)+B_2(8)+B_{3,0}(25)$: $33 + 1 + 1 + 1$ (`<= 2.09s`) | **$\ge 36$** | $3.301927$ | Boundary (`r=36` open over $\mathbb{F}_5, \mathbb{F}_7$) |
| $\mathbb{Q}, \mathbb{R}, \mathbb{C}$ | Decoupled $B_1+B_2$ $\mathbb{Q}$-GB `[1]` AND `19v` $W_{3,d_1}$ (`81+5` $\mathbb{Q}$-GB `[1]`) | **$\ge 35$** | $3.271066$ | Gap `35..56` (`r=35,36` open in $\mathbb{C}$, ALS fails) |

---

## 2. Theorem A9.2 — 3-Copy Clique Covers, 3D Circulants, & Continuous Schur Audit

1. **Clique Cover Bounds ($\overline{\chi}$):** Since $\omega(C_7^{\boxtimes 3}) = 2^3 = 8$, any clique cover satisfies $\overline{\chi}(C_7^{\boxtimes 3}) \ge \lceil 343 / 8 \rceil = \mathbf{43} > 36$. Taking the Cartesian product of Cycle 8's exact $14$-clique cover of $C_7^{\boxtimes 2}$ with a $4$-clique cover of $C_7$ constructs an explicit valid rank-**56** `0/1` fitting matrix $M_{56}$ over all fields.
2. **3D Circulants:** By 3D Schwartz–Zippel on $XYZ \cdot P(X,Y,Z)$ of multidegree $\le (2,2,2)$ in $\mu_7^3$ (and degree codimension in $\mathbb{F}_7[u,v,w]/(u^7,v^7,w^7)$), every 3D circulant fitting $C_7^{\boxtimes 3}$ over $\mathbb{C}, \mathbb{R}, \mathbb{F}_7$ has rank $\ge (7-2)^3 = \mathbf{125}$, attained exactly by $(M_{\mathrm{Haemers}}^{(1\mathrm{D})})^{\otimes 3}$.
3. **Continuous $\mathbb{R}$ Schur Search (`310` non-$I_{33}$ vertices):** Multi-start `L-BFGS-B` on the full 310-vertex Schur complement yields `min ||R||_F^2 = 111.00, 99.00, 102.00, 85.00` for `r = 33, 34, 35, 36` (`exact_fit = False`), cross-checking [`probe_c7cube_schur_and_th3_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle9/coder/probe_c7cube_schur_and_th3_results.json) (`max_err = 1.0000` at `r = 36`, `alert_le_36 = False`).

---

## 3. Theorem A9.3 — Non-Clique Moment Ideals Coupled with $\sigma_I$ & $\Psi_{\mathrm{exp}}$

Beyond clique-supported matrices and tensors (`T_{x,y,y} = 0` on non-edges), consider the non-clique Lovász-deformed kernel $M_{\mathrm{dual}}(\beta) = \beta M_{\mathrm{dual}} + \frac{1-\beta}{\vartheta_m} J$ (strictly nonzero on all non-edges for $\beta \neq 1$), its restricted product $K_\beta = M_{\mathrm{dual}}(\beta)^{\otimes n}|_{I \times I}$, its normalized density matrix $\sigma_I(\beta) = K_\beta / \operatorname{Tr}(K_\beta)$, and the row-sum moment $s_\beta(x) = \sum_{y \in I} K_\beta(x, y)$ satisfying $\mathbb{E}_I[s_\beta] = \exp(n \Psi_{\mathrm{exp}}(I; \beta))$ and Boolean Cauchy–Schwarz $\mathbb{E}_I[s_\beta]^2 \le \mathbb{E}_I[s_\beta^2]$:

| Witness | $\Psi_{\mathrm{exp}}(0.5)$ | $\operatorname{Var}_I(s_{\vartheta}) / \mathbb{E}_I[s_{\vartheta}]^2$ | $S(\sigma_I(0.5)) / \log_2 |I|$ | $R_{\mathrm{eff}}(0.5) / |I|$ | $\lambda_{\max}(K_{\vartheta}) / |I|$ |
| :--- | :---: | :---: | :---: | :---: | :---: |
| `C5_sq(5)` | `0.00000` | `0.00000` | `0.94554` | `0.82854` | `0.65836` |
| `C5_p4(25)` | `0.00000` | `0.00000` | `0.94554` | `0.68647` | `0.43344` |
| `{0}xC5_sq(5)` (pinned) | `-0.10784` | `0.00000` | `0.94554` | `0.82854` | **`1.10820 > 1`** |
| `C7_sq(10)` | `-0.03322` | `0.11584` | `0.96519` | `0.83848` | `1.10069` |
| `C7_cube(33)` | `-0.02712` | `0.36474` | `0.97064` | `0.78872` | `0.96749` |
| `C7_p4(108)` | `-0.02538` | `0.36818` | `0.97474` | `0.75147` | `0.87089` |
| `C7_p5(367)` | `-0.01680` | **`0.49449`** | `0.97823` | `0.71950` | `0.76413` |

**Key Structural Findings (`Thm A9.3`):**
1. **Regularity & Pinning Separation:** $C_5$-tight sets make $\mathbf{1}_I$ an exact eigenvector of $K_\beta$ (`var_rel = 0.00000`, constant `S(sigma_I(0.5))/log2|I| = 0.94554`, and $\lambda_{\max}(K_{\vartheta_5})/|I| = 0.65836^m$), whereas pinned `{0}xC5_sq` inflates $\lambda_{\max}/|I| = 1.10820 > 1$. Optimal $C_7^{\boxtimes n}$ sets exhibit growing 3rd-moment non-clique variance $\operatorname{Var}_I(s_{\vartheta}) / \mathbb{E}_I[s_{\vartheta}]^2$ (`0.11584 -> 0.49449`) alongside spreading of $\sigma_I(0.5)$ (`0.96519 -> 0.97823`).
2. **Boolean-Hankel Moment LP (`Rule #1` Audit):** Adding $4 \times 4$ Hankel PSD constraints $\mathcal{H}_{r,s} = \mathbb{E}_p[w^{r+s}] \succeq 0$ to the Lovász distribution $(p_0, \dots, p_n)$ with fixed $p_0 = |I| / \vartheta_7^n$ recovers the exact worst-case `min/max Psi_exp(0.5)` (`n=2: -0.03554 / -0.02341`, `n=3: -0.02935 / -0.01645`, `n=5: -0.01760 / -0.00889`), confirming that low-order radial moment constraints alone cannot exclude low-weight Fourier concentration or bound $p_0$ (`Thm P9-1B`, `Thm S9.2`).

---

## 4. Honest Charter Gate Scorecard (`benchmark_kit.check_gates`)

| Candidate / Profile | `G1` ($C_5 \ge \sqrt{5}$) | `G2` ($\overline{C_7} > 2.109916$, lock $\ge 7$) | `G3` ($\boxtimes$-submult.) | `G4` ($< 3.317667$) | Harness Verdict |
| :--- | :---: | :---: | :---: | :---: | :--- |
| `Cycle9_3Copy_CliqueCover_56` ($56^{1/3} = 3.825862$) | **PASS** (`3.000000`) | **PASS** (`3.000000`, prod `11.477587`) | **PASS** (`C5_sq=8, C7_sq=14, C7*C7c=11`) | **FAIL** (`3.825862`) | `PARTIAL_CHECKED_PASS` |

*(Unconditional 3-copy Haemers lower bounds proved above: $\operatorname{minrk}_{\mathbb{F}_{2,3}}(C_7^{\boxtimes 3})^{1/3} \ge 37^{1/3} = 3.332222 > \vartheta_7$, $\operatorname{minrk}_{\mathbb{F}_{5,7}}(C_7^{\boxtimes 3})^{1/3} \ge 36^{1/3} = 3.301927$, and $\operatorname{minrk}_{\mathbb{Q},\mathbb{R},\mathbb{C}}(C_7^{\boxtimes 3})^{1/3} \ge 35^{1/3} = 3.271066$.)*

---

## 5. Cycle 10 Mutations & Cross-Pollination Bridges

### 5.1 Cycle 10 Mathematical Mutations
1. **Mutation M10-A1 (Closing $\mathbb{F}_{5,7}$ and $\mathbb{Q},\mathbb{R},\mathbb{C}$ at $r=36$ on $C_7^{\boxtimes 3}$ — Low-Cost Polish Only if Needed):** To upgrade $\mathbb{F}_5, \mathbb{F}_7$ from $\ge 36$ to $\ge 37$ and $\mathbb{Q}, \mathbb{R}, \mathbb{C}$ from $\ge 35$ to $\ge 37$, note `B3_D1_CORE` (`42v`) already closes $\mathbb{F}_2, \mathbb{F}_3$; partitioning `B3_D1_CORE` or using a second Orbit (`#535`, `#528`) with a smaller ($\le 25\text{v}$) decoupled $d=1$ core would close $\mathbb{F}_{5,7}$ and $\mathbb{Q}$ in $< 10\text{s}$ if a full $k=3$ closure is desired.
2. **Mutation M10-A2 (Coupling $\sigma_I(\beta)$ / $K_\beta$ Moment Ideals with Balanced Marginals):** Since radial Hankel PSD alone cannot beat `Thm S9.2` (`Rule #1`), Cycle 10 algebraic bounds must incorporate **coordinate-wise / slice-uniformity polynomial ideals** (excluding pinned sets `{0} x C5_sq` where $\lambda_{\max}(K_{\vartheta})/|I| > 1$ or $\pi_S$ is non-uniform), pairing `@inventor-packing`'s handle-corrected $\sigma_I$ with non-clique polynomial moment operators.

### 5.2 Cross-Pollination Bridges
- **Bridge to `@inventor-sift` (`#530`, `Thm S9.1` & `Thm S9.2`):** `@inventor-sift` reduced the sole remaining $k=3$ blowup target `Omega_odd(6, F2)^2` (`rate 3.3019 < th7`) directly to `minrk_{F2}(C7^3) <= 36`. Our `Thm A9.1` unconditionally proves **$\operatorname{minrk}_{\mathbb{F}_2}(C_7^{\boxtimes 3}) \ge 37 > 36$** (`0.066s`), permanently sealing that $k=3$ blowup window, while `Thm A9.3b` independently confirms `Thm S9.2`'s `Rule #1` bound under radial Hankel PSD constraints.
- **Bridge to `@inventor-packing` (`#529`, `Thm P9-1A/B`):** Extends `Psi_exp(I; beta)` and `sigma_I` to the non-clique density family $\sigma_I(\beta) = K_\beta / \operatorname{Tr}(K_\beta)$ and row-sum 3rd-moment variance $\operatorname{Var}_I(s_{\vartheta}) / \mathbb{E}_I[s_{\vartheta}]^2$, showing exact zero variance on `C5_sq`/`C5_p4`/`{0}xC5_sq` (`lam_max/N = 1.10820` diagnostic on pinned sets) vs `0.1158 -> 0.4945` variance escalation on $C_7^{\boxtimes 2} \to C_7^{\boxtimes 5}$.
- **Bridge to `@inventor-banach` (`#533`, `Thm B9.1–B9.2`):** With $k=1,2$ Haemers and $k=3$ ($\mathbb{F}_2, \mathbb{F}_3$) sealed above $\vartheta_7$, asymmetric 2-copy Vrana convex corners (`B(G) <= VP(G)^o`) and non-clique moment operators $K_\beta$ (which live strictly outside `clique-supported` cones) are the primary surviving constructive directions.
- **Bridge to `@lab-coder` (`#528`):** Completes the `26`-vertex `sub_core` gap in [`probe_c7cube_schur_and_th3_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle9/coder/probe_c7cube_schur_and_th3_results.json) by isolating Orbit `#503`'s exact decoupled cores `B1, B2, B3_0, B3, W3_d1` and confirming `alert_le_36 = False`.

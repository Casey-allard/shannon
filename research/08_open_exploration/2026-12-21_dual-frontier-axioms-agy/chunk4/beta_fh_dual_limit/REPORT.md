# Team `Beta-FH-Dual-And-Limit` — Chunk 4 Report

**Program:** Beta (Dual & Asymptotic Resolution of FitzGerald–Horn Sandwich $\mathcal{H}_n^{(\alpha)}$)  
**Deliverables:** [script.py](script.py) (`81.81 s`, Python 3.15, exit `0`, **zero warnings under `-B -W error`**) · [results.json](results.json)  
**Constants:** $s = 2\cos(\pi/7) = 1.801937735805$ ($s^3 - s^2 - 2s + 1 = 0$), $c_2 = s - 1 = 0.801937735805$, $c_3 = 2s - s^2 = \frac{1}{s+1} = 0.356895867892$, $\vartheta(C_7) = \frac{7s}{s+2} = 3.317667207394$, $\vartheta(C_7)^2 = 11.006915699018$, $\vartheta(C_7)^3 = 36.517283269184$, $\vartheta(\overline{C_7}) = 2.109916264175$, $\Theta_{\mathrm{LB}}(C_7) = 3.2588407547461085$ (`C23`).

---

## Executive Summary

| Finding | Tag | Core Certified Result |
|---|---|---|
| **Conic-Hull vs Single-Matrix Equality** | **`PROVED`** | For every simple graph $G$ and every $\alpha > 0$, $\phi_{\mathcal{H}^{(\alpha)}}(G) = \tilde{\phi}_{\mathcal{H}^{(\alpha)}}(G)$ (since $X^{(r)} \ge 0$ and $\sum t_r X^{(r)}_E = 0$ force $X^{(r)}_E = 0$). Only symmetry averaging uses convexity, so $\tilde{\phi}_{\mathcal{H}^{(\alpha)}}^{\mathrm{sym}}(G) \le \phi_{\mathcal{H}^{(\alpha)}}(G)$. |
| **Instant Saturation at $k = 2$ ($C_7^{\boxtimes 2}$)** | **`PROVED`** | Explicit rank-17, 3-eigenvalue $B_2$-symmetric matrix $X_*^{(2)} \in \mathcal{DNN}_{49}$ with entries in $\mathbb{Q}(s)$ on the Lovász optimal face of $C_7^{\boxtimes 2}$ achieves $\langle J_{49}, X_*^{(2)}\rangle / 49 = \vartheta(C_7)^2$ (`err = +1.78e-15`) and satisfies $(X_*^{(2)})^{\circ \alpha} \succ 0$ for **ALL** $\alpha > 1$ (rigorous 3-region proof: Taylor at $1^+$, Lipschitz grid, diagonal dominance for $\alpha \ge 3.2923$). Hence **$\phi_{\mathcal{H}^{(\alpha)}}(C_7^{\boxtimes 2})^{1/2} = \vartheta(C_7)$ and $\lim_{k\to\infty}\phi_{\mathcal{H}^{(\alpha)}}(C_7^{\boxtimes k})^{1/k} = \vartheta(C_7)$ EXACTLY for ALL $\alpha \ge 1$!** |
| **Saturation at $k = 3$ ($C_7^{\boxtimes 3}$) & all $k \ge 2$** | **`EXACT_NUMERICAL`** | Analytic center $X_{\mathrm{ac}}^{(3)}$ on the 7D $B_3$-symmetric Lovász optimal face of $C_7^{\boxtimes 3}$ (`rank = 219/343`) achieves `36.517283266632` (`err = -2.55e-09`, `min_df1_ker = +0.088313`, `dense_min = +8.88e-05` on `[1.001, 20]`, `alpha_dom = 3.0895`). Writing every $k \ge 2$ as $k = 2a + 3b$ saturates $\phi_{\mathcal{H}^{(\alpha)}}(C_7^{\boxtimes k})^{1/k} = \vartheta(C_7)$ for **all** $k \ge 2$. |
| **$k = 1$ ($C_7$) Non-Circulant Check** | **`EXACT_NUMERICAL`** | Across all 5 $\alpha \in \{1.25, 1.40, 1.50, 1.75, 1.90\}$, 21-variable non-circulant multi-start SLSQP collapses back to the exact `D_7`-circulant (`diff <= 3.04e-09`, `std_diag <= 5.52e-07`). |
| **Factorized $\varepsilon_k$ Scaling (`I_7/7`, `I_3_avg`)** | **`PROVED` / `EXACT_NUMERICAL`** | For factorized $(1-\varepsilon)X_{\mathrm{lov}}^{\otimes k} + \varepsilon X_{\mathrm{CP}}^{\otimes k}$, $\varepsilon_k$ **increases** with $k$ (exact Krawtchouk DP, $k=1\dots 8$; closed form for `I_7/7` matches to `1.499e-15`). Zero sacrifice ($\varepsilon = 0$) is attained instead by the **non-factorized** cross-orbit entries `(1,2), (1,3)` of $X_*^{(2)}$ on the Lovász optimal face itself! |
| **Calibration Graphs (`C_5^2`, `C_7⊠Cbar_7`, `G_27`)** | **`PROVED`** | `C_5^2 = 5.0`, `C_7 ⊠ Cbar_7 = 7.0`, and Haemers **`G_27 = 9.0`** for all $\alpha \ge 1$ (exact Bose–Mesner proof: $\lambda_{\min}(X_{\mathrm{lov}}(G_{27})^{\circ \alpha}) = (1 - 2^{1-\alpha})/27^\alpha > 0\ \forall \alpha > 1$). |
| **Dual Cone $(\mathcal{H}_n^{(\alpha)})^*$ & Submultiplicativity** | **`PROVED` + `EXACT_NUMERICAL`** | Naive Fréchet gradient $G_\alpha$ fails $(\mathcal{H}_7^{(\alpha)})^*$ for all 5 $\alpha$ (and fails $\mathcal{COP}_7$ for `1.75, 1.90`). True separating hyperplane $W_\alpha = \lambda_\alpha I_7 + y_\alpha A_{C_7} - J_7 \in (\mathcal{H}_7^{(\alpha)})^* \setminus \mathcal{PSD}_7$ fails $W_\alpha \otimes W_\alpha \in \mathcal{COP}_{49}$ (`-0.0230` to `-0.0338`) and $W_\alpha \otimes P_{\mathrm{rk1}} \in \mathcal{COP}_{14}$ (exact match to $\lambda_{\min}(W_\alpha)$ to $\le 1.79\times 10^{-15}$), while $W_\alpha \otimes P_{\mathrm{CP}_3} \in \mathcal{COP}_{21}$ (`+3.08e-03` to `+3.13e-03`). **No** $\otimes$-closed subcone of $(\mathcal{H}_n^{(\alpha)})^*$ can contain $W_\alpha$, and no $W_2 \in (\mathcal{H}_{49}^{(\alpha)})^*$ can beat $\vartheta(C_7)^2$ on $C_7^{\boxtimes 2}$. |

---

## 1. Goal A — Exact $k = 1, 2, 3$ Sequence & Asymptotic Limit of $\phi_{\mathcal{H}^{(\alpha)}}(C_7^{\boxtimes k})^{1/k}$

### 1.1 Conic-Hull vs Single-Matrix Slice (`PROVED`)

Let $\hat{\mathcal{H}}_n^{(\alpha)} = \{X \in \mathcal{DNN}_n : X^{\circ \alpha} \succeq 0\}$ (non-convex for $\alpha \ne 1$) and $\mathcal{H}_n^{(\alpha)} = \operatorname{cone}(\hat{\mathcal{H}}_n^{(\alpha)})$. For any simple graph $G = ([n], E)$:
$$\phi_{\mathcal{H}^{(\alpha)}}(G) = \sup\{\langle J_n, X\rangle : \operatorname{tr}(X)=1,\; X_E=0,\; X \in \mathcal{H}_n^{(\alpha)}\} = \sup\{\langle J_n, X\rangle : \operatorname{tr}(X)=1,\; X_E=0,\; X \in \hat{\mathcal{H}}_n^{(\alpha)}\} = \tilde{\phi}_{\mathcal{H}^{(\alpha)}}(G).$$
*Proof:* $\tilde{\phi} \le \phi$ is trivial. Conversely, any $X = \sum_r t_r X^{(r)}$ with $t_r > 0$, $\operatorname{tr}(X^{(r)}) = 1$, $X^{(r)} \in \hat{\mathcal{H}}_n^{(\alpha)}$, $\operatorname{tr}(X) = \sum_r t_r = 1$, and $X_E = 0$ satisfies $X^{(r)}_{ij} = 0$ for every $\{i,j\} \in E$ and every $r$ (because $X^{(r)} \ge 0$ entrywise). Thus each $X^{(r)}$ is individually feasible for $\tilde{\phi}$ and $\langle J, X\rangle = \sum_r t_r \langle J, X^{(r)}\rangle \le \tilde{\phi}$. $\square$

*(Nuance: symmetry averaging **does** invoke convexity, so the $\mathrm{Aut}(G)$-invariant slice optimum obeys $\tilde{\phi}_{\mathcal{H}^{(\alpha)}}^{\mathrm{sym}}(G) \le \phi_{\mathcal{H}^{(\alpha)}}(G)$, and a convex combination of non-circulant points beats the circulant value iff a single non-circulant point does.)*

### 1.2 Complete $k = 1, 2, 3$ Table Across $\alpha \in \{1.25, 1.40, 1.50, 1.75, 1.90, 2.00\}$

| $\alpha$ | $k=1$ `D_7` opt (`C_7`) | $k=1$ `D_7` int. UB | $k=1$ 21-var non-circ (diff) | $k=1$ `I_3` / `I_3avg` blend | $k=2$ `I_10avg` blend $\sqrt{\cdot}$ (`t_min`) | $k=2$ **exact $X_*^{(2)}$** $\sqrt{\cdot}$ (`λ_min`) | $k=3$ `M_33avg` blend $\sqrt[3]{\cdot}$ (`t_min`) | $k=3$ **$X_{\mathrm{ac}}^{(3)}$** $\sqrt[3]{\cdot}$ (`λ_min`) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `1.25` | `3.30309110` | `3.30370057` | `3.30309110` (`+3.04e-09`) | `3.03980` / `3.28891` | `3.304849` (`0.08431`) | **`3.31766721`** (`+0.099153`) | `3.304918` (`0.11923`) | **`3.31766721`** (`+0.047321`) |
| `1.40` | `3.30126198` | `3.30219453` | `3.30126198` (`+4.44e-16`) | `3.14719` / `3.28614` | `3.306639` (`0.07255`) | **`3.31766721`** (`+0.158518`) | `3.306009` (`0.10906`) | **`3.31766721`** (`+0.093038`) |
| `1.50` | `3.30188582` | `3.30219453` | `3.30188582` (`+1.43e-10`) | `3.20563` / `3.28781` | `3.308153` (`0.06260`) | **`3.31766721`** (`+0.197575`) | `3.307245` (`0.09754`) | **`3.31766721`** (`+0.127805`) |
| `1.75` | `3.30780467` | `3.30821869` | `3.30780467` (`+2.09e-09`) | `3.28443` / `3.29965` | `3.312611` (`0.03330`) | **`3.31766721`** (`+0.292138`) | `3.311662` (`0.05627`) | **`3.31766721`** (`+0.222466`) |
| `1.90` | `3.31338594` | `3.31424286` | `3.31338594` (`+4.44e-16`) | `3.30725` / `3.30999` | `3.315596` (`0.01365`) | **`3.31766721`** (`+0.346110`) | `3.315093` (`0.02415`) | **`3.31766721`** (`+0.280972`) |
| `2.00` | `3.31766721` | `3.31766721` | — (`X_lov` exact) | — | `3.317667` (`0.00000`) | **`3.31766721`** (`+0.380737`) | `3.317667` (`0.00000`) | **`3.31766721`** (`+0.319612`) |

*(All `k = 1` non-circulant runs satisfy `std_diag <= 5.52e-07`, giving no symmetry-breaking gain on $C_7$. For `k = 3`, `seed_C7_d3_M33.txt` was re-verified: 33 vertices, zero conflicts in $C_7^{\boxtimes 3}$.)*

### 1.3 Exact Instant-Saturation Theorem (`PROVED` at $k = 2$ for ALL $\alpha \ge 1$!)

**Why the single-letter obstruction vanishes immediately at $k = 2$:**  
On $C_7$, the Lovász dual $W_{\mathrm{lov}}(C_7) = \vartheta I + y_{\mathrm{lov}} A_{C_7} - J_7$ vanishes at $k = 0$ and $k = \pm 3$. On $C_7^{\boxtimes 2}$, the product matrix $(\vartheta I + y_{\mathrm{lov}} A_{C_7})^{\otimes 2} - J_{49}$ is dual-feasible and vanishes on the **entire cross** $\{k_1 = \pm 3 \text{ or } k_2 = \pm 3\} \cup \{(0,0)\}$ — **not** just on the corner $\{(0,0), (0,\pm 3), (\pm 3, 0), (\pm 3, \pm 3)\}$ where $X_{\mathrm{lov}}(C_7)^{\otimes 2}$ lives. This unlocks the extra strong-product non-edge orbits `(1, 2)` and `(1, 3)` (which are strictly zero in $X_{\mathrm{lov}}(C_7)^{\otimes 2}$!).

**Theorem ($X_*^{(2)} \in \mathcal{H}_{49}^{(\alpha)}$ for ALL $\alpha \ge 1$, `PROVED`).**  
Let $s = 2\cos(\pi/7)$ ($s^3 - s^2 - 2s + 1 = 0$), $c_2 = s - 1$, $c_3 = 2s - s^2 = \frac{1}{s+1}$. Define the $B_2$-symmetric ($\mathbb{Z}_7^2$-circulant, diagonal `1`, edges `(0,1), (1,1)` = `0`) matrix $X_*^{(2)}$ by its 7 non-edge orbit values:

| Orbit $(d_1, d_2)$ | Mult. | Exact algebraic expression in $\mathbb{Q}(s)$ | Numerical value |
|---|---:|---|---:|
| `(0, 2)` | 4 | $c_2 c_3 = \frac{s-1}{s+1}$ | `0.286208264216` |
| `(0, 3)` | 4 | $0$ | `0.000000000000` |
| `(1, 2)` | 8 | $\frac{3s^2 - 6s + 2}{2}$ | `0.464656198162` |
| `(1, 3)` | 8 | $\frac{(s-1)^2}{2} = \frac{c_2^2}{2}$ | `0.321552066054` |
| `(2, 2)` | 4 | $0$ | `0.000000000000` |
| `(2, 3)` | 8 | $\frac{c_3}{2} = \frac{2s - s^2}{2}$ | `0.178447933946` |
| `(3, 3)` | 4 | $c_2 c_3 = \frac{s-1}{s+1}$ | `0.286208264216` |

Then:
1. **Exact PSD & rank 17:** $X_*^{(2)}$ has only **3 distinct nonzero eigenvalues**: `11.0069156990` (mult 1, freq `(0,0)`), `3.0541886882` (mult 8, freq `(1,3)`), `1.6949468494` (mult 8, freq `(2,3)`), and `0` (mult 32, min computed eig `-6.66e-16`).
2. **Exact Lovász optimum:** $\langle J_{49}, X_*^{(2)}\rangle / 49 = \vartheta(C_7)^2 = 11.006915699018$ (`err = +1.78e-15`).
3. **Strict feasibility $(X_*^{(2)})^{\circ \alpha} \succ 0$ for ALL $\alpha > 1$ (3-region rigorous enclosure across all 10 frequency orbits):**
   - *Region 1* $(1, 1 + \delta_r]$: Taylor bound $f_r(\alpha) \ge (\alpha-1)(f_r'(1) - \frac{M_2}{2}(\alpha-1)) > 0$ using global $M_2 = \sum |c_o| x_o (\ln x_o)^2$ and strictly positive $f_r'(1)$ on all 7 zero-at-1 orbits:
     - `(0,1)` & `(2,2)`: $f'(1) = +1.94946451$ ($\delta = 0.34874$)
     - `(0,2)` & `(3,3)`: $f'(1) = +0.39278641$ ($\delta = 0.10660$)
     - `(0,3)` & `(1,1)`: $f'(1) = +0.69765274$ ($\delta = 0.14336$)
     - `(1,2)`: $f'(1) = +0.65099722$ ($\delta = 0.13086$)
   - *Region 2* $[1 + \delta_r, 3.2923]$: 2,000-subinterval certified Lipschitz bound $\min(f(a_i), f(a_{i+1})) - \frac{1}{2}M_{1,\mathrm{loc}} h_a \ge +4.04151\times 10^{-2} > 0$ on every orbit.
   - *Region 3* $[3.2923, \infty)$: diagonal dominance $\sum |c_o| x_o^{\alpha_{\mathrm{dom}}} \le 0.99 < 1$ implies $f_r(\alpha) \ge 0.01 > 0$.
4. **Immediate Corollary:** Since $\mathcal{H}_n^{(\alpha)} \subseteq \mathcal{DNN}_n \subseteq \mathcal{PSD}_n$ and $\mathcal{H}_m^{(\alpha)} \otimes \mathcal{H}_n^{(\alpha)} \subseteq \mathcal{H}_{mn}^{(\alpha)}$,
   $$\phi_{\mathcal{H}^{(\alpha)}}(C_7^{\boxtimes 2k})^{1/(2k)} = \vartheta(C_7)\ \ \forall k \ge 1 \quad \Longrightarrow \quad \lim_{k\to\infty} \phi_{\mathcal{H}^{(\alpha)}}(C_7^{\boxtimes k})^{1/k} = \vartheta(C_7) \quad \forall \alpha \ge 1!$$
   Moreover, $X_{\mathrm{ac}}^{(3)}$ (`EXACT_NUMERICAL`, `16` $B_3$-orbits, `20` freq orbits, `9` kernel orbits, `min_df1_ker = +0.088313`, `alpha_dom = 3.0895`) saturates $k = 3$, hence writing every $k \ge 2$ as $k = 2a + 3b$ saturates **all** $k \ge 2$.
   *(Bonus: $X_*^{(2)}$ is an explicit rank-17 matrix in $\bigl(\bigcap_{\alpha \ge 1} \mathcal{H}_{49}^{(\alpha)}\bigr) \setminus \mathcal{CP}_{49}$, since $11.0069 > \alpha(C_7^{\boxtimes 2}) = 10$.)*

### 1.4 Exact Krawtchouk DP $\varepsilon_k$ Scaling for Factorized Perturbations $(1-\varepsilon)X_{\mathrm{lov}}^{\otimes k} + \varepsilon X_{\mathrm{CP}}^{\otimes k}$

For factorized $D_7^k$-circulants (no `(1,2)`/`(1,3)` cross-orbits), $\varepsilon_k$ **does NOT converge to 0** — it **increases** with $k$ because $\lambda_0(X_{\mathrm{lov}}^{\circ \alpha}) > \lambda_0(X_{\mathrm{CP}}^{\circ \alpha})$:

| Family ($\alpha$) | $\lambda_0$ ratio | $k=1$ | $k=2$ | $k=3$ | $k=4$ | $k=5$ | $k=6$ | $k=8$ | $\varepsilon_k \to 0$? |
|---|---:|---:|---:|---:|---:|---:|---:|---:|:---:|
| `I_7/7` (`1.50`) | `2.8627` | `0.0184` | `0.0504` | `0.1293` | `0.2870` | `0.5074` | `0.7104` | `0.9214` | **NO** ($\to 1$) |
| `I_3_avg` (`1.50`) | `1.1573` | `0.0940` | `0.1027` | `0.1122` | `0.1225` | `0.1335` | `0.1454` | `0.1717` | **NO** (grows) |
| `I_3_avg` (`1.90`) | `1.1949` | `0.0242` | `0.0266` | `0.0292` | `0.0321` | `0.0352` | `0.0387` | `0.0466` | **NO** (grows) |

- For `I_7/7`, the exact analytic formula $(1-\varepsilon_k)^\alpha = (1 + \mu_{\max}^{k-1}|\mu_{\min}|)^{-1}$ (`mu_max = 2.862711`, `mu_min = -0.028178` at `a=1.50`) matches the Krawtchouk DP to **`1.499e-15`**.
- **Contrast:** Factorized `CP` perturbations fail to send $\varepsilon_k \to 0$, whereas the **non-factorized** cross-orbit matrix $X_*^{(2)}$ achieves **$\varepsilon = 0$ identically** at $k = 2$.

### 1.5 Calibration Graphs (`C_5`, `C_5^2`, `Cbar_7`, `C_7 ⊠ Cbar_7`, `G_27`)

| Graph | $\phi_{\mathcal{H}^{(\alpha)}}(G)$ ($\forall \alpha \ge 1$) | Certificate (`PROVED`) | $\lambda_{\min}(X_{\mathrm{lov}}^{\circ 1.50})$ |
|---|---:|---|---:|
| `C_5` | $\sqrt{5} = 2.236068$ | $X_{\mathrm{lov}}(C_5) \in \mathcal{H}_5^{(\alpha)}$ | `+0.213849` |
| `C_5^2` | **`5.000000`** | $X_{\mathrm{lov}}(C_5)^{\otimes 2} \in \mathcal{H}_{25}^{(\alpha)}$ | `+0.045731` |
| `Cbar_7` | `2.109916` | $X_{\mathrm{lov}}(\overline{C_7}) \in \mathcal{H}_7^{(\alpha)}$ | `+0.255045` |
| `C_7 ⊠ Cbar_7` | **`7.000000`** | Rank-1 7-IS atom $\in \mathcal{CP}_{49} \subseteq \mathcal{H}_{49}^{(\alpha)}$ | (exact rank-1) |
| **`G_27`** (Haemers) | **`9.000000`** | Bose–Mesner $X_{\mathrm{lov}} = \frac{1}{27}(I + \frac{1}{2}\overline{A})$, $\lambda_{\min}(X_{\mathrm{lov}}^{\circ \alpha}) = \frac{1 - 2^{1-\alpha}}{27^\alpha} > 0\ \forall \alpha > 1$ | `+2.087679e-03` |

---

## 2. Goal B — Dual Cone $(\mathcal{H}_n^{(\alpha)})^*$ & Submultiplicativity Barrier

### 2.1 Naive Fréchet Gradient $G_\alpha$ vs True Separating Hyperplane $W_\alpha$

The $D_7$-symmetrized Fréchet derivative of $\lambda_2(X^{\circ \alpha})$ at $X_{\mathrm{lov}}(C_7)$ is
$$G_\alpha = \frac{\alpha}{7}\!\left(I_7 + c_2^{\alpha-1}\cos\!\left(\tfrac{8\pi}{7}\right)A_2 + c_3^{\alpha-1}\cos\!\left(\tfrac{12\pi}{7}\right)A_3\right)$$
(zero on all edges since $0^{\alpha-1} = 0$ for $\alpha > 1$). Because $\hat{\mathcal{H}}_7^{(\alpha)}$ is non-convex and $x \mapsto x^\alpha$ is convex (not concave), **$G_\alpha \notin (\mathcal{H}_7^{(\alpha)})^*$ for ALL 5 tested $\alpha$** (and fails even $\mathcal{COP}_7$ for $\alpha = 1.75, 1.90$).

Constructing the true $D_7$-invariant separating hyperplane $W_\alpha = \lambda_\alpha I_7 + y_\alpha A_{C_7} - J_7$ with $\lambda_\alpha = \phi_{\mathcal{H}^{(\alpha)}}(C_7) + 0.1(\vartheta(C_7) - \phi_{\mathcal{H}^{(\alpha)}}(C_7))$ and $y_\alpha = y_{\mathrm{COP}}(\lambda_\alpha) + 0.05$ produces a dual functional **adversarially certified strictly nonnegative** on $\mathcal{CP}_7$, $D_7$-circulants, 28-variable non-circulant $\hat{\mathcal{H}}_7^{(\alpha)}$, and random extreme rays (`EXACT_NUMERICAL`):

| $\alpha$ | `G_α` `<G,X_lov>` | `G_α` `min_CP` | `G_α` `min_H` | `W_α` ($\lambda_\alpha$, $y_\alpha$) | `W_α` `<W,X_lov>` | `W_α` `min_H` | `W_α` $\lambda_{\min}$ | $W_\alpha^{\otimes 2}$ `min` (`∈COP_49`?) | $W_\alpha \otimes P_{\mathrm{rk1}}$ (`err` vs $\lambda_{\min}$) | $W_\alpha \otimes P_{\mathrm{CP}_3}$ `min` (`∈COP_21`?) |
|---:|---:|---:|---:|---|---:|---:|---:|---:|---:|---:|
| `1.25` | `-0.004193` | `+0.000472` | `-0.000880` | `(3.3045, 1.9152)` | `-0.013119` | `+0.001429` | `-0.146571` | **`-0.032095`** (`NO`) | `-0.026571` (`9.44e-16`) | `+3.09e-03` (`YES`) |
| `1.40` | `-0.005641` | `+0.000274` | `-0.001794` | `(3.3029, 1.9183)` | `-0.014765` | `+0.001639` | `-0.153721` | **`-0.033768`** (`NO`) | `-0.027954` (`3.33e-16`) | `+3.08e-03` (`YES`) |
| `1.50` | `-0.006038` | `+0.000235` | `-0.002160` | `(3.3035, 1.9172)` | `-0.014203` | `+0.001583` | `-0.151281` | **`-0.033197`** (`NO`) | `-0.026306` (`1.11e-16`) | `+3.09e-03` (`YES`) |
| `1.75` | `-0.004770` | `-0.000113` | `-0.002077` | `(3.3088, 1.9074)` | `-0.008876` | `+0.000986` | `-0.128211` | **`-0.027896`** (`NO`) | `-0.022751` (`5.83e-16`) | `+3.11e-03` (`YES`) |
| `1.90` | `-0.002341` | `-0.000128` | `-0.001113` | `(3.3138, 1.8982)` | `-0.003853` | `+0.000428` | `-0.106593` | **`-0.023007`** (`NO`) | `-0.018832` (`1.79e-15`) | `+3.13e-03` (`YES`) |

### 2.2 Exact Dual No-Go Theorem (`PROVED`)

For every $\alpha \in (1, 2)$:
1. **The full dual cone $(\mathcal{H}_n^{(\alpha)})^*$ is NOT $\otimes$-closed:** Since $\mathcal{H}_n^{(\alpha)} \subseteq \mathcal{DNN}_n \subseteq \mathcal{PSD}_n$, we have $\mathcal{PSD}_n \subseteq (\mathcal{H}_n^{(\alpha)})^*$. By Chunk 2 Theorem 1, $(\mathcal{H}_m^{(\alpha)})^* \otimes \mathcal{PSD}_n \subseteq \mathcal{COP}_{mn}$ forces $(\mathcal{H}_m^{(\alpha)})^* = \mathcal{PSD}_m$, contradicting $W_\alpha \in (\mathcal{H}_7^{(\alpha)})^* \setminus \mathcal{PSD}_7$.
2. **NO $\otimes$-closed subcone $\mathcal{C}_n \subseteq (\mathcal{H}_n^{(\alpha)})^*$ (even excluding $\mathcal{PSD}_2$!) can contain $W_\alpha$:** Tensor closure forces $W_\alpha^{\otimes 2} \in \mathcal{C}_{49} \subseteq (\mathcal{H}_{49}^{(\alpha)})^* \subseteq \mathcal{COP}_{49}$, directly refuted for all 5 tested $\alpha$ by explicit negative simplex vectors (`-0.023007` to `-0.033768`).
3. **No dual certificate in $(\mathcal{H}_{49}^{(\alpha)})^*$ can beat $\vartheta(C_7)^2$ on $C_7^{\boxtimes 2}$:** By our exact $X_*^{(2)} \in \mathcal{H}_{49}^{(\alpha)}$ theorem, every $W_2 \in (\mathcal{H}_{49}^{(\alpha)})^*$ satisfies $\langle W_2, X_*^{(2)}\rangle \ge 0$, capping any dual $C_7^{\boxtimes 2}$ upper bound at $\ge \vartheta(C_7)^2$.

---

## 3. Verdict & Closure of the FitzGerald–Horn Line

Chunk 4 **permanently closes** the FitzGerald–Horn sandwich family $\mathcal{H}_n^{(\alpha)}$ from **both** primal and dual directions:
- **Primal asymptotic limit:** Despite the genuine single-letter separation $\phi_{\mathcal{H}^{(\alpha)}}(C_7) < \vartheta(C_7)$ for $\alpha \in (1, 2)$, the extra strong-product cross-orbits `(1, 2), (1, 3)` on the Lovász optimal face of $C_7^{\boxtimes 2}$ instantly restore exact saturation $\phi_{\mathcal{H}^{(\alpha)}}(C_7^{\boxtimes k})^{1/k} = \vartheta(C_7)$ for **all** $k \ge 2$ and **all** $\alpha \ge 1$ (`PROVED` via $X_*^{(2)}$ for even $k$ and Fekete's limit; `EXACT_NUMERICAL` via $X_{\mathrm{ac}}^{(3)}$ for all $k \ge 2$).
- **Dual submultiplicativity:** $(\mathcal{H}_n^{(\alpha)})^*$ admits no $\otimes$-closed subcone containing $W_\alpha$, and no matrix $W_2 \in (\mathcal{H}_{49}^{(\alpha)})^*$ beats $\vartheta(C_7)^2$.

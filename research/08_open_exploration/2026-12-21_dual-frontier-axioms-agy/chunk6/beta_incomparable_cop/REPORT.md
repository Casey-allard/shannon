# Team `Beta-Incomparable-COP-Search` — Chunk 6 Report

**Program:** Beta (Attacking the Last Surviving Conic-Duality Zone: $\otimes$-Closed Subcones of $\mathcal{COP}_n$ Incomparable with $\mathcal{PSD}_n$)  
**Deliverables:** [script.py](script.py) (`301.53 s`, Python 3.15, exit `0`, **zero warnings under `-B -W error`**) · [results.json](results.json)  
**Constants:** $\vartheta(C_5) = \sqrt{5} = 2.236068$, $y_{\mathrm{lov}}(C_5) = \frac{5-\sqrt{5}}{2} = 1.381966$, $\vartheta(C_7) = \frac{7s}{s+2} = 3.317667$, $y_{\mathrm{lov}}(C_7) = \frac{7}{s+2} = 1.841166$, $\vartheta(\overline{C_7}) = 2.109916$, $\vartheta(C_7)^2 = 11.006916$ ($s = 2\cos(\pi/7)$).

---

## Executive Summary

| Finding | Tag | Core Certified Result |
|---|---|---|
| **Complete Classification of $\otimes$-Closed Subfamilies of $\mathcal{COP}$** | **`PROVED`** | **Universal Theorem:** Let $\mathcal{C} = \{\mathcal{C}_n\}_{n \ge 1}$ be **any** family of subsets (not assumed convex, closed, or symmetric) with $\mathcal{C}_n \subseteq \mathcal{COP}_n$ and $\mathcal{C}_m \otimes \mathcal{C}_n \subseteq \mathcal{C}_{mn}$. Then **either** $\mathcal{C}_n \subseteq \mathcal{PSD}_n\ \forall n$, **or** $\mathcal{C}_n \subseteq \mathcal{NN}_n\ \forall n$. **No incomparable $\otimes$-closed cone inside $\mathcal{COP}$ exists at all.** |
| **Exact Characterization of $\mathcal{K}_m^\otimes$** | **`PROVED`** | $\mathcal{K}_m^\otimes := \{W \in \mathcal{COP}_m : W^{\otimes k} \in \mathcal{COP}_{m^k}\ \forall k \ge 1\} = \mathcal{PSD}_m \cup \mathcal{NN}_m$ **EXACTLY** for all $m \ge 1$. |
| **Conic-Duality Closure of Program Beta (Unshifted $W_G \otimes W_H$)** | **`PROVED` / `REFUTED`** | Case (i) ($\mathcal{C}_n \subseteq \mathcal{PSD}_n$) forces $\mathcal{C}_n^* \supseteq \mathcal{PSD}_n \implies \phi_{\mathcal{C}^*}(G) \ge \vartheta(G)$ (and even $\phi_{\mathcal{C}^* \cap \mathcal{NN}}(C_7) \ge \vartheta'(C_7) = \vartheta(C_7)$). Case (ii) ($\mathcal{C}_n \subseteq \mathcal{NN}_n$) forces $\mathcal{C}_n^* \supseteq \mathcal{NN}_n \implies \phi_{\mathcal{C}^*}(G) = +\infty$ for every non-complete graph. |
| **3×3 Split Ansatz $z(\alpha, \beta, \gamma)$** | **`PROVED`** | On $u_1 = v_+ \otimes v_+$, $u_2 = v_+ \otimes v_- + v_- \otimes v_+$, $u_3 = v_- \otimes v_-$ ($v = v_+ - v_-$, $v^T W v < 0$), the $3 \times 3$ Gram matrix is **always entrywise $\ge 0$** (`M3_nonneg = True` on all 4 classic witnesses), because $(v \otimes v)$ has eigenvalue $\lambda^2 > 0$. |
| **4-Family Verification of $\mathcal{K}_m^\otimes = \mathcal{PSD}_m \cup \mathcal{NN}_m$** | **`PROVED` / `EXACT_NUMERICAL`** | **0 survivors** across all classic witnesses (`H_5`, `W_d(3.30)`, `W_*`, `W_{K^(1)}`), all `31/31` non-PSD `C_5` and `23/23` non-PSD `C_7` grid points (all fail at `k = 2`), the entire `n = 3` `PSD + NN` family `W(c)` (all `c > 0` fail at `k = 2` via exact zero-ray proof!), and `72/72` random exceptional matrices (`n = 5, 6, 7`). |
| **Exact `k^*(ε)` Scaling at $\lambda = \vartheta - \varepsilon$** | **`PROVED` + `EXACT_NUMERICAL`** | Universal 2-atom theorem bound scales as $k^*_{\mathrm{thm}}(\varepsilon) = \Theta(1/\varepsilon)$ (`eps*k^*_thm → 0.01162` on $C_5$, `→ 0.09696` on $C_7$). **Stronger fact:** direct simplex optimization gives **$k^*(\varepsilon) = 2$ for ALL $\varepsilon > 0$ down to $10^{-5}$** on both $C_5$ (exact $S_5$ proof: $-(1 + \frac{3\sqrt{5}}{5})\varepsilon = -2.341641\varepsilon$) and $C_7$ (14-vertex boundary zero of $W_{\mathrm{lov}}^{\otimes 2}$: $-0.9743\varepsilon$). |
| **Shifted-Lovász Escape $(W_G + J) \otimes (W_H + J) - J$** | **`EXACT_NUMERICAL` / `OPEN`** | Lovász's actual product is $M_G \otimes M_H - J_{mn}$, **not** $W_G \otimes W_H$. For $C_7$ at $\lambda = 3.30 < \vartheta(C_7)$, $y_{\mathrm{COP}}^{(1)}(3.30) = 1.8737$ fails $k=2$ (`-0.002408`), but raising $y$ to $y_{\mathrm{COP}}^{(2)}(3.30) = 1.8872$ (e.g. `y = 1.90`) numerically passes `M^{⊗2}-J_{49} ∈ COP_{49}` (`+0.00232`; `y = 3.30` is **`PROVED`** via Motzkin–Straus: `+0.08900`) and kills $X_*^{(2)}$ (`-0.11692`). However, Complement Duality with $M_{\mathrm{lov}}(\overline{C_7})$ fails identically on the diagonal 7-IS (`λ·ϑ(Cbar_7)/7 - 1 = -0.00533 < 0` for all $y$), and $\inf\{\lambda : \exists y,\; M(\lambda,y)^{\otimes k} - J_{7^k} \in \mathcal{COP}_{7^k}\ \forall k\}$ reduces directly to computing $\Theta(C_7)$ from above. |

---

## 1. Goal A — Universal Theorem & Exact Characterization of $\mathcal{K}_m^\otimes$

### 1.1 Why the $3 \times 3$ Split Ansatz Never Fails (`PROVED`)
For any $W \in \mathcal{COP}_m \setminus \mathcal{PSD}_m$ with unit eigenvector $v = v_+ - v_-$ ($v_+, v_- \ge 0$, disjoint supports) and eigenvalue $\lambda < 0$, let $a = v_+^T W v_+ \ge 0$, $c = v_-^T W v_- \ge 0$, and $b = v_+^T W v_-$. Since $a + c - 2b = \lambda < 0$, we have $b > (a + c)/2 \ge 0$ (and $v_+, v_- \ne 0$). On the three disjoint-support nonnegative vectors $u_1 = v_+ \otimes v_+$, $u_2 = v_+ \otimes v_- + v_- \otimes v_+$, $u_3 = v_- \otimes v_-$, the $3 \times 3$ quadratic form matrix of $W \otimes W$ is
$$M_3 = \begin{pmatrix} a^2 & 2ab & b^2 \\ 2ab & 2(ac + b^2) & 2bc \\ b^2 & 2bc & c^2 \end{pmatrix}.$$
Every entry of $M_3$ is $\ge 0$ (cross-checked against explicit $W \otimes W$ to `< 1e-11` on `H_5` and `W_d(3.30)`), so $z(\alpha, \beta, \gamma)^T (W \otimes W) z(\alpha, \beta, \gamma) \ge 0$ for all $\alpha, \beta, \gamma \ge 0$. The failure mode is **not** $v \otimes v$ (eigenvalue $\lambda^2 > 0$), but pairing the negative quadratic form $v^T W v < 0$ with a **negative entry** $W_{ij} < 0$.

### 1.2 Universal Classification Theorem (`PROVED`)

**Theorem.** Let $A \in \mathcal{COP}_m \setminus \mathcal{PSD}_m$ and $B \in \mathcal{COP}_{m'} \setminus \mathcal{NN}_{m'}$ (for any $m, m' \ge 1$). Then there exists a finite integer $r \ge 1$ such that $A^{\otimes r} \otimes B \notin \mathcal{COP}_{m^r m'}$.

*Proof.*
1. Since $A \notin \mathcal{PSD}_m$, choose $v \in \mathbb{R}^m$ with $v^T A v < 0$ and write $v = x_1 - x_2$ with $x_1, x_2 \in \mathbb{R}^m_{\ge 0}$. Set $a = x_1^T A x_1 \ge 0$, $c = x_2^T A x_2 \ge 0$, $b = x_1^T A x_2$. Then $a + c - 2b = v^T A v < 0 \implies 2b > a + c \ge 2\sqrt{ac} \ge 0 \implies b > \sqrt{ac} \ge 0$.
2. Since $B \notin \mathcal{NN}_{m'}$, choose $i, j$ with $B_{ij} < 0$. Since $B \in \mathcal{COP}_{m'}$, $B_{ii} \ge 0$ and $B_{jj} \ge 0$ (so $i \ne j$).
3. For any integer $r \ge 1$ and scalars $\alpha, \beta > 0$, the vector
   $$z = \alpha (x_1^{\otimes r} \otimes e_i) + \beta (x_2^{\otimes r} \otimes e_j) \in \mathbb{R}^{m^r m'}_{\ge 0}$$
   satisfies the exact identity
   $$z^T (A^{\otimes r} \otimes B) z = \alpha^2 (a^r B_{ii}) + 2\alpha\beta (b^r B_{ij}) + \beta^2 (c^r B_{jj}).$$
   - **If $a = 0$ or $B_{ii} = 0$:** take $r = 1$, $\alpha = 1$, and $0 < \beta < \frac{2 b |B_{ij}|}{c B_{jj} + 1}$, giving $z^T (A \otimes B) z < 0$. (Symmetrically if $c = 0$ or $B_{jj} = 0$.)
   - **If $a, c, B_{ii}, B_{jj} > 0$:** then $\tau := b/\sqrt{ac} > 1$. Choose $r = \max\!\bigl(1, \lfloor \ln(\sqrt{B_{ii}B_{jj}}/|B_{ij}|)/\ln \tau \rfloor + 1\bigr)$ so $\tau^r |B_{ij}| > \sqrt{B_{ii}B_{jj}}$, and set $\alpha = \sqrt{c^r B_{jj}} > 0$, $\beta = \sqrt{a^r B_{ii}} > 0$. Then
     $$z^T (A^{\otimes r} \otimes B) z = 2 (ac)^r \sqrt{B_{ii}B_{jj}}\bigl(\sqrt{B_{ii}B_{jj}} - \tau^r |B_{ij}|\bigr) < 0.$$
   $\square$

**Corollaries (`PROVED`):**
1. **$\mathcal{K}_m^\otimes = \mathcal{PSD}_m \cup \mathcal{NN}_m$ exactly** for all $m \ge 1$ (take $A = B = W$ for $\subseteq$; conversely $\mathcal{PSD}$ and $\mathcal{NN}$ are both closed under $\otimes$ and contained in $\mathcal{COP}$).
2. **No incomparable $\otimes$-closed subfamily of $\mathcal{COP}$ exists:** Any family $\mathcal{C} = \{\mathcal{C}_n\}_{n \ge 1}$ with $\mathcal{C}_n \subseteq \mathcal{COP}_n$ and $\mathcal{C}_m \otimes \mathcal{C}_n \subseteq \mathcal{C}_{mn}$ cannot contain both some $A \in \mathcal{C}_m \setminus \mathcal{PSD}_m$ and some $B \in \mathcal{C}_{m'} \setminus \mathcal{NN}_{m'}$ (else $A^{\otimes r} \otimes B \in \mathcal{C}_{m^r m'} \subseteq \mathcal{COP}_{m^r m'}$, contradiction). Hence either $\mathcal{C}_n \subseteq \mathcal{PSD}_n\ \forall n$ or $\mathcal{C}_n \subseteq \mathcal{NN}_n\ \forall n$.
3. **Conic-duality consequence:** If $\mathcal{C}_n \subseteq \mathcal{PSD}_n\ \forall n$, then $\mathcal{PSD}_n \subseteq \mathcal{C}_n^*$, so $\phi_{\mathcal{C}^*}(G) \ge \vartheta(G)$ (and even $\phi_{\mathcal{C}^* \cap \mathcal{NN}}(C_7) \ge \vartheta'(C_7) = \vartheta(C_7)$). If $\mathcal{C}_n \subseteq \mathcal{NN}_n\ \forall n$, then $\mathcal{NN}_n \subseteq \mathcal{C}_n^*$, so for any non-complete graph $G$ with non-edge $\{u, v\}$, $X_t = \frac{1}{2} I_{\{u,v\}} + t(E_{uv}+E_{vu}) \in \mathcal{NN}_n$ gives $\phi_{\mathcal{C}^*}(G) = +\infty$.

---

## 2. Verification Across All 4 Families

### 2.1 Family 1 — Classic Exceptional Copositive Witnesses

| Matrix | Dim | $\lambda_{\min}(W)$ | $M_3$ min entry ($\ge 0$?) | $\tau$ | Thm $k^* \le r^* + 1$ | Thm $q_{\mathrm{simplex}}$ | Direct `SLSQP` $k^*$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| `Horn H_5` | `5` | `-1.23607` | `+2.861e-04` (`True`) | `26.57677` | **`2`** (`r*=1`) | `-0.256473` (`kron_err=5.55e-17`) | **`2`** |
| `W_d(3.30)` (`y=1.873687`) | `7` | `-0.07627` | `+5.553e-02` (`True`) | `1.16144` | **`7`** (`r*=6`) | `-1.512e-06` | **`2`** (`-0.01751`) |
| `W_* = 10(I+A_{C_7^2})-J` | `49` | `-24.05813` | `+5.405e+00` (`True`) | `6.92289` | **`3`** (`r*=2`) | `-1.212403` | — (`dim=2401`) |
| `W_{K^(1)} = 10.27I+11.183A-J` | `49` | `-27.81721` | `+7.574e+00` (`True`) | `6.20192` | **`3`** (`r*=2`) | `-1.568239` | — (`dim=2401`) |

*(Horn zero-ray sanity check: $x = (0.5, 0.5, 0, 0, 0)$ gives `0.0`. `W_d(3.30)` exact `C_7` copositivity check: `+4.56e-13`.)*

### 2.2 Family 2 — `D_n`-Circulant Sweeps (`C_5`, `C_7`) & Exact $k^*(\varepsilon)$ Scaling Law
- **Exact $C_5$ boundary (`PROVED` + `EXACT_NUMERICAL`):** $y_{\mathrm{COP}}(\lambda) = \frac{\lambda(3-\lambda)}{\lambda-1}$ on $[2, \sqrt{5}]$, verified against exact subset-KKT binary search to **`4.07e-12`**.
- **2D grid sweeps:** **`0/31`** non-PSD $C_5$ points and **`0/23`** non-PSD $C_7$ points survive $W^{\otimes 2} \in \mathcal{COP}$ (`SLSQP`).
- **Scaling as $\lambda = \vartheta - \varepsilon \to \vartheta^-$ (8 points from `1e-1` down to `1e-5`):**

| $\varepsilon$ | $C_5$: $(\tau-1)/\varepsilon$ | $C_5$: $k^*_{\mathrm{thm}}$ | $C_5$: $\varepsilon \cdot k^*_{\mathrm{thm}}$ | $C_5$: true `k=2` `SLSQP` | $C_7$: $(\tau-1)/\varepsilon$ | $C_7$: $k^*_{\mathrm{thm}}$ | $C_7$: $\varepsilon \cdot k^*_{\mathrm{thm}}$ | $C_7$: true `k=2` `SLSQP` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `1e-01` | `30.01` | `2` | `0.2000` | — | `12.37` | `2` | `0.2000` | — |
| `3e-02` | `20.64` | `2` | `0.0600` | — | `9.14` | `5` | `0.1500` | — |
| `1e-02` | `18.87` | `3` | `0.0300` | `-2.348e-02` | `8.73` | `11` | `0.1100` | `-9.838e-03` |
| `3e-03` | `18.87` | `5` | `0.0150` | — | `8.60` | `34` | `0.1020` | — |
| `1e-03` | `19.22` | `13` | `0.0130` | `-2.342e-03` | `8.57` | `100` | `0.1000` | `-9.752e-04` |
| `3e-04` | `18.16` | `40` | `0.0120` | — | `8.81` | `320` | `0.0960` | — |
| `1e-04` | `18.31` | `117` | `0.0117` | `-2.342e-04` | `8.79` | `958` | `0.0958` | `-9.743e-05` |
| `1e-05` | `18.27` | `1162` | `0.0116` | `-2.342e-05` | `8.67` | `9696` | `0.0970` | `-8.938e-06` |

- **Exact $C_5$ `k^* = 2` proof (`PROVED`):** On the 5-independent set $S_5 = \{(i, 2i+2 \bmod 5)\}$ of $C_5^{\boxtimes 2}$,
  $$z_{S_5}^T W(\lambda, y)^{\otimes 2} z_{S_5} = \frac{(\lambda - 1)^2 - 4(y - 1)}{5}.$$
  At $(\sqrt{5}, y_{\mathrm{lov}})$ this equals `0` identically (`6.66e-17` numerically), and along $y = y_{\mathrm{COP}}(\sqrt{5}-\varepsilon)$ its derivative gives $-\bigl(1 + \frac{3\sqrt{5}}{5}\bigr)\varepsilon + O(\varepsilon^2) = -2.341641\,\varepsilon < 0$ (matching `-2.341647e-05` at `eps = 1e-5` to 6 digits!).
- **Exact $C_7$ `k^* = 2` witness (`EXACT_NUMERICAL`):** A 14-vertex simplex vector $z_0 \in \Delta_{48}$ gives $z_0^T W_{\mathrm{lov}}^{\otimes 2} z_0 = 5.71 \times 10^{-9}$ and $z_0^T W(\vartheta - \varepsilon, y_{\mathrm{COP}})^{\otimes 2} z_0 \approx -0.9743\,\varepsilon < 0$ down to $\varepsilon = 10^{-5}$.
- Thus the **theorem's 2-atom upper bound** scales as $\Theta(1/\varepsilon)$, while the **actual** first failing power on both $C_5$ and $C_7$ is **$k^*(\varepsilon) = 2$ for all tested $\varepsilon > 0$**.

### 2.3 Family 3 — Explicit `PSD + NN` Decompositions ($W = P + N$)
For $W = P + N$ ($P \in \mathcal{PSD}_m, N \in \mathcal{NN}_m$), $W \otimes W = P \otimes P + N \otimes N + (P \otimes N + N \otimes P)$, where only the cross term $P \otimes N + N \otimes P$ can violate $\mathcal{COP}$ (`min_simplex = -1.000` on $P_{3,\mathrm{neg}} \otimes N_3 + N_3 \otimes P_{3,\mathrm{neg}}$).
- **Entrywise nonnegative control:** $W = uu^T + 2(J_3 - I_3)$ ($u = (1,1,-1)$) has `min_entry = +1.0 >= 0`, `min_eig = -2.0 < 0` $\implies W \in \mathcal{NN}_3 \setminus \mathcal{PSD}_3 \subseteq \mathcal{K}_3^\otimes$ trivially.
- **Exact one-negative-entry family (`PROVED`):** $W(c) = uu^T + c(E_{01}+E_{10}+E_{12}+E_{21})$ has $W_{02} = -1 < 0$ and zero ray $x_1 = (\frac{1}{2}, 0, \frac{1}{2})$ with $x_1^T W(c) x_1 = 0$ and $x_1^T W(c) e_1 = c > 0$. Setting $z = \alpha(x_1 \otimes e_0) + \beta(e_1 \otimes e_2) \ge 0$ gives
  $$z^T (W(c) \otimes W(c)) z = \beta(\beta - 2 c \alpha) < 0 \qquad \text{for ALL } c > 0 \text{ ALREADY at } k = 2!$$
  Verified across $c \in \{0.25, 0.50, 0.75, 1.00, 1.25, 1.50, 2.00, 3.00, 5.00\}$ (all fail `k = 2, 3, 4`; at `c = 1.0`: `k2 = -0.63636, k3 = -1.67857, k4 = -3.69565`; even `c = 0.01` gives `-7.450e-05 < 0`) and on strictly copositive $W(1) + \varepsilon I_3$ ($\varepsilon \in \{0.05, 0.2, 0.5\}$: all fail at `k = 2`, `thm_k^* <= 2`).

### 2.4 Family 4 — Random Exceptional Copositive Matrices (`n = 5, 6, 7`)
Across **72** randomly generated matrices in $\mathcal{COP}_n \setminus (\mathcal{PSD}_n \cup \mathcal{NN}_n)$ (random `PSD + NN`, `D_n`-circulants, and strictly copositive `H_5` extensions to `n = 6`): **`72/72` proved outside $\mathcal{K}^\otimes$ (`0` survivors!)**, `60/72` already at `k = 2`, `max k^*_thm = 16`.

---

## 3. Goal B — The Shifted-Lovász Escape $M_G \otimes M_H - J_{mn} \in \mathcal{COP}_{mn}$

Lovász's submultiplicativity proof uses $W_G = M_G - J_m$ and forms **$M_G \otimes M_H - J_{mn} = (W_G + J_m) \otimes (W_H + J_n) - J_{mn}$**, **not** $W_G \otimes W_H$! Thus our Universal Theorem kills **all** unshifted $\otimes$-closed cones $\mathcal{C}_n \subseteq \mathcal{COP}_n$, leaving only the shifted tensor condition:
$$\mathcal{M}^\otimes_m := \bigl\{M \in \mathbb{S}^m : M^{\otimes k} - J_{m^k} \in \mathcal{COP}_{m^k}\ \forall k \ge 1\bigr\}.$$

- **$C_5$ (`PROVED`):** On $S_5$, $x_{S_5}^T (M(\lambda, y)^{\otimes 2} - J_{25}) x_{S_5} = \lambda^2/5 - 1 < 0$ for every $\lambda < \sqrt{5}$ (e.g. `lam = 2.23: -0.005420`). Hence no $\lambda < \vartheta(C_5)$ survives $k = 2$.
- **$C_7$ (`EXACT_NUMERICAL` + `PROVED` at `y = 3.30`):**

| $\lambda$ | $y_{\mathrm{COP}}^{(1)}$ | `min_Δ48` at $y_{\mathrm{COP}}^{(1)}$ | `y_COP^(2)` needed | `S_10` ($\lambda^2/10 - 1$) | $\langle M^{\otimes 2}-J_{49}, X_*^{(2)}\rangle$ | $C_7 \boxtimes \overline{C_7}$ diag (`λϑ(C̄_7)/7 - 1`) |
|---:|---:|---:|---:|---:|---:|---:|
| `3.10000` | `2.5364` | `-0.058766` | `INFEAS` ($<\sqrt{10}$) | `-0.03900` | `-1.39692` | `-0.06561` |
| `3.16200` | `2.2803` | `-0.034009` | `INFEAS` ($<\sqrt{10}$) | `-0.00018` | `-1.00867` | `-0.04692` |
| `3.20000` | `2.1333` | `-0.019574` | `2.416341` | `+0.02400` | `-0.76692` | `-0.03547` |
| `3.25884` | `1.9533` | `-0.009914` | `2.023738` | `+0.06200` | `-0.38688` | `-0.01773` |
| `3.30000` | `1.8737` | `-0.002408` | **`1.887184`** | `+0.08900` | **`-0.11692`** | **`-0.00533`** |
| `3.31000` | `1.8552` | `-0.000900` | `1.859882` | `+0.09561` | `-0.05082` | `-0.00231` |
| `3.31767` | `1.8412` | `+0.000000` | `y_lov` | `+0.10069` | `0.00000` | `0.00000` |

- At $\lambda = 3.30$, sweeping $y$ gives `k2 min_Δ48`: `y=1.90: +0.00232`, `y=2.00: +0.01858`, `y=2.20: +0.04266`, `y=2.50: +0.06399`, `y=3.30: +0.08900` (**`PROVED`** via Motzkin–Straus!), `y=5.00: +0.08900`.
- **Two structural facts about $\mathcal{M}^\otimes$:**
  1. For any $M(\lambda, y)$ with $\lambda < \vartheta(C_7)$, $M(\lambda, y)^{\otimes 2} - J_{49}$ kills $X_*^{(2)}$ ($\lambda^2 - \vartheta(C_7)^2 < 0$), so whenever it lies in $\mathcal{COP}_{49}$ it is automatically exceptional ($\in \mathcal{COP}_{49} \setminus (\mathcal{PSD}_{49} + \mathcal{NN}_{49})$).
  2. **Complement Duality fails** against $M_{\mathrm{lov}}(\overline{C_7}) = \vartheta(\overline{C_7})(I_7 + c_2 A_2 + c_3 A_3)$ (`M_lov - J_7 ∈ PSD_7`): on the diagonal 7-IS of $C_7 \boxtimes \overline{C_7}$, edge weights $y$ vanish and yield $\lambda \vartheta(\overline{C_7})/7 - 1 < 0$ for all $\lambda < \vartheta(C_7)$.
  3. **Exact equivalence to $\Theta(C_7)$:** Because $x = \frac{1}{|S|}\mathbf{1}_S$ on any IS $S$ of $C_7^{\boxtimes k}$ forces $\lambda \ge |S|^{1/k}$, checking whether $(\lambda, y)$ lies in the shifted cone $\mathcal{M}^\otimes_7$ for all $k \ge 1$ is **literally** certifying $\Theta(C_7) \le \lambda$ from above (not a single-letter relaxation that separates from $\Theta(C_7)$).

---

## 4. Bottom Line for Chunk 7+

1. **Unshifted conic duality via $\otimes$-closed cones $\mathcal{C}_n \subseteq \mathcal{COP}_n$ is 100% CLOSED (`PROVED`).** Our Universal Theorem rules out **every** incomparable $\otimes$-closed subfamily of $\mathcal{COP}$ — convex or non-convex — leaving only $\mathcal{PSD}_n$ (capped at $\ge \vartheta(C_7)$) and $\mathcal{NN}_n$ ($+\infty$ on non-complete graphs).
2. **Shifted-Lovász tensor copositivity** $M^{\otimes k} - J_{m^k} \in \mathcal{COP}_{m^k}$ (or a tractable $\otimes$-submultiplicative **sufficient condition** for it, e.g., $M^{\otimes k} - J_{m^k} \in \mathcal{K}_{m^k}^{(r)}$ or a **bounded-degree non-PSD certificate** such as `M(3.30, 1.90) ∈ M^⊗_7`!) is **the ONLY surviving dual escape** — and notice that `script.py` did **not** yet prove SOS/Parrilo membership for `M(3.30, 1.90)^{⊗2} - J_{49}` or check `y_COP^(3)(3.30)` (`seed_C7_d3_M33.txt` was not parsed in `script.py`, so `C7_33_IS_check` is `null`).

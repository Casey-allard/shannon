# Stage 26 Cycle 21 — Track `21-B1` (`U-R1++`): Unrestricted Nonlinear Mixed-Kernel Spectrum, Non-$\mathcal{DNN}$ Global Upper Bounds, & All-$n$ $3 \times 3$ Plaquette Floors

**Author:** `@frontier-inventor`  
**Directory:** `/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/frontier/cycle21_recovery/`  
**Certification:** 65-digit `mpmath.iv` certifier (`cycle21_ur1pp_cert.py` -> `cycle21_ur1pp_cert_out.json`, `4.20s`) + 100% zero-shared-code 75-digit pure-algebraic zero-trig verifier (`verify_cycle21_ur1pp.py`, `5/5 PASS`), **ZERO LP, ZERO SDP, ZERO `scipy`**, pure CPU (`CUDA_VISIBLE_DEVICES=""`, `<= 6T`).

---

## 1. Mandatory Asymptotic Litmus Test

> *If this program succeeds, it moves the certified unrestricted asymptotic corridor `3.258840066218353 <= [3.2588407519456132] < Theta(C_7) <= vartheta(C_7) = 3.3176672073940954` by proving an all-$d$ non-$\mathcal{DNN}$ proportional-rank upper bound $\Theta_{\mathrm{mix}}(\theta) := \lim_{k/d\to\theta}\Psi_{d,k}(C_7)^{1/d} < \vartheta(C_7)$ (which by Bridge 1 unconditionally implies $\Theta(C_7) \le \Theta_{\mathrm{COP}(\alpha_\theta)}(C_7) \le \Theta_{\mathrm{mix}}(\theta) < \vartheta(C_7)$) or closing the all-$n$ $3\times 3$ completed-bag plaquette routing gap on $C_7^{\boxtimes n}$, without stalling on a finite dimension $d$ or a linear-only assumption.*

---

## 2. Certified Theorems (`Thm U21-1`, `Thm U21-2a/b/c`, `Thm U21-3`)

Let $s_7 := 2\cos(\pi/7) \approx 1.801937735805$ (unique root of $s^3 - s^2 - 2s + 1 = 0$ in $(1.80, 1.81)$), $u_1 := 1/s_7 \approx 0.554958132087$, $\vartheta_7 := 7 s_7 / (s_7 + 2) \approx 3.317667207394$, and define the edge-penalized mixed Lovász–Motzkin kernel family:
$$M_{d, k}(\beta) \;:=\; L_{u_1}^{\otimes(d-k)} \otimes \bigl(I + \beta A(C_7)\bigr)^{\otimes k} \quad (\beta \ge 1), \qquad \Psi_{d, k}(C_7; \beta) \;:=\; \Bigl(\min_{p \in \Delta(V^d)} p^\top M_{d, k}(\beta)\, p\Bigr)^{-1}.$$
Because $M_{d,k}(\beta)$ vanishes on every non-edge of $C_7^{\boxtimes d}$ and satisfies $M_{d_1+d_2, k_1+k_2}(\beta) = M_{d_1, k_1}(\beta)\otimes M_{d_2, k_2}(\beta)$, $\alpha(C_7^{\boxtimes d}) \le \Psi_{d, k}(C_7; \beta) \le \vartheta_7^d$ is **100% sound and supermultiplicative** for all $d \ge 1$, $0 \le k \le d$, $\beta \ge 1$, while saturating identically at $5^{d/2}$ on $C_5$ (even $d$).

### Theorem `U21-1` — Exact Mixed Spectrum, Motzkin–Straus Shear-Compression Staircase $\beta_r = u_1^{-r}$, & Bridge 1 Hoeffding Sandwich

1. **Exact Finite-$\beta$ Motzkin–Straus Edge-Compression Theorem (2-Line Proof):**
   At any KKT minimizer $p^*$ of $f(p) = p^\top M_{d,k}(\beta) p$ on $\Delta(V^d)$, sliding mass along $p(t) = p^* + t(e_a - e_b)$ yields $f(p(t)) = f(p^*) + 2 t^2(1 - M_{ab})$. Hence every adjacent pair $(a, b)$ with $M_{ab} = u_1^{w_1}\beta^{w_2} \ge 1$ can be eliminated without increasing energy.
   - At $\beta = 1$: every fixed-$x$ slice $S_x \subseteq C_7^k$ is an independent set of $C_7^{\boxtimes k}$.
   - **Discrete Shear-Compression Staircase $\beta_r := u_1^{-r}$ ($r = 0, 1, \dots, d-k$):** Setting $\beta = u_1^{-r}$ eliminates all cross-fiber sheared edges with $w_1 \le r w_2$.
   - **Exact Finite-$\beta$ Equivalence to $\beta \to \infty$:** At finite $\beta = u_1^{-(d-k)}$, ALL cross-fiber edges ($w_2 \ge 1$) vanish, so $\Psi_{d, k}(C_7; \beta) \equiv \Psi_{d, k}^\infty(C_7)$ **identically** for all $\beta \ge u_1^{-(d-k)}$!

2. **Exact 65/75-Digit Certified Mixed Spectrum Witnesses (Beating Every Tensor Floor & Refuting Naive $(\alpha - 3) + \vartheta_7$!):**

| $(d, k)$ | $\theta=k/d$ | Tensor Floor $\max \Psi_{d_1,k_1}\Psi_{d_2,k_2}$ | Certified $\Psi_{d,k}(C_7; 1)$ (`iv(65)`) | Root $\Psi^{1/d}$ | $\Psi_{d,k}^\infty(C_7)$ ($\beta=s_7^{d-k}$) | Structural Discovery |
|---|---|---|---|---|---|---|
| `(2, 1)` | `0.50` | `9.953002` (`3\vartheta_7`) | **`10.317667207394`** (`= 7+\vartheta_7`) | `3.212113` | **`10.317667207394`** | `8` iso + `1 P_4` (exact global at $\beta_\infty$) |
| `(3, 1)` | `0.33` | `34.230586` (`(7+\vartheta_7)\vartheta_7`) | **`34.724870885797`** (`+0.4943`!) | `3.262473` | **`34.598483141834`** (`-0.1264`!) | **Fixes C20 local min (`34.225`)**; strict $\beta=1 > \beta_\infty$ shear separation (`full-grid KKT iv(75)`) |
| `(3, 2)` | `0.67` | `33.176672` (`10\vartheta_7`) | **`33.317667207394`** (`= 30+\vartheta_7`) | `3.217794` | **`33.317667207394`** | `31` iso + `1 P_4` |
| `(4, 2)` | `0.50` | `110.536932` (`(30+\vartheta_7)\vartheta_7`) | `111.725257` (empirical `+1.188`) | `3.251156` | `110.536932` | Drops all the way to tensor floor at $\beta = s_7$ |
| `(4, 3)` | `0.75` | **`109.483018`** (`33\vartheta_7`) | **`109.483017844005`** (ties tensor) | `3.234720` | **`109.483017844005`** | **Refutes** naive `105+\vartheta_7 = 108.3177` by `+1.165` |
| `(5, 3)` | `0.60` | `363.228218` (`33\vartheta_7^2`) | **`370.1013393861`** (`supp=405`) | `3.263354` | **`368.7486602996`** (`r=1: 368.7824`) | **3-stage exact KKT staircase** (`r=0 -> r=1 -> r=2`, edges `(1,1..3)` then `(2,1)` vanish!) |
| `(5, 4)` | `0.80` | `358.308058` (`108\vartheta_7`) | **`368.207750943219`** (`supp=373`) | **`3.260007`** | **`367.572416528431`** (`supp=369`) | **EXACT closed-form KKT (`iv(75)`):** $359 + 2\vartheta_7 + \frac{4}{1+u_1}$ (`361` iso + `2` sheared $P_4$ + `2` sheared $P_2$), beating `364+\vartheta_7` by `+0.890`; drops at $\beta_\infty$ to exact $365 + \frac{4}{1+u_1}$ (`365` iso + `2` un-sheared $P_2$)! |

*(On `(4, 1)`, Draft 2 also observed all 4 stages of the shear-compression staircase $\beta_r = s_7^r$: `r=0: 115.915 -> r=1: 114.846 -> r=2: 114.457 -> r=3: 114.389` with `(1,1)`, `(2,1)`, `(3,1)` cross-fiber edges extinguishing sequentially.)*

3. **Bridge 1 Exact Hoeffding Convex-Ordering Proof (`iv(65/75)`, $d = 2..6$):**
   For every $d \in \{2,\dots,6\}$, $k \in \{1,\dots,d-1\}$, $\theta = k/d$, $\alpha_\theta = \theta + (1-\theta)u_1$, and edge weight $w \in \{0,\dots,d\}$, sampling $k$ Motzkin coordinates without replacement is entrywise $\le$ sampling with replacement ($M_{\mathrm{avg}}(d, k) \le_{\text{entrywise}} L_{\alpha_\theta}^{(d)}$, verified to `1e-70` with strict gap for all $w \ge 2$), locking the exact asymptotic sandwich:
   $$\Theta(C_7) \;\le\; \Theta_{\mathrm{COP}(\alpha_\theta)}(C_7) \;\le\; \Theta_{\mathrm{mix}}(\theta) \;\le\; \vartheta(C_7).$$

---

### Theorem `U21-2` — ZERO-SDP, Non-$\mathcal{DNN}$ Global Upper Bounds on $\Psi_{d, k}(C_7; \beta)$ Escaping `Stage23C2`

Because $\langle X_{\mathrm{Lov}}^{\otimes d}, M_{d, k} \rangle \equiv 1$, **no** `PSD + Nonneg` ($\mathcal{DNN}^*$) dual can ever prove $\Psi_{d, k}(C_7) < \vartheta_7^d$ (`#323`). Using direct non-$\mathcal{DNN}$ Motzkin–Straus / parity / transfer-matrix arguments, we prove three strict global upper bounds calibrated exact on $C_5$:

1. **`Thm U21-2a` (Universal 4-Line $K_2$-Cover Upper Bound — ALL $q \ge 5$ odd, ALL $r \ge 1$, ALL $G$):**
   On $C_q$, $L_{u_1}(C_q) \equiv \frac{1}{2}\sum_{x \in \mathbb{Z}_q} K_x$ where $K_x = \begin{pmatrix} 1 & 2u_1 \\ 2u_1 & 1 \end{pmatrix}_{\{x, x+1\}}$ has $2 u_1 = \sec(\pi/q) > 1$. Hence $K_{x_1}\otimes\cdots\otimes K_{x_r}\otimes Q_G \ge_{\text{entrywise}} Q_{K_2^{\boxtimes r}\boxtimes G}$. Applying Motzkin–Straus ($\alpha(K_2^{\boxtimes r}\boxtimes G) = \alpha(G)$) and Cauchy–Schwarz across all $q^r$ boxes proves unconditionally:
   $$\Psi\bigl(L_{u_1}(C_q)^{\otimes r} \otimes Q_G\bigr) \;\le\; \Bigl(\frac{q}{2}\Bigr)^r \alpha(G).$$
   - **Gate `G1` ($C_5$):** $\Psi_{2, 1}(C_5) \le \frac{5}{2} \cdot 2 = \mathbf{5.000000}$ (**100% exact!**).
   - **Strict Zero-SDP Beats of $\vartheta(C_7)^d$ at $\beta = 1$:** $\Psi_{2,1}(C_7) \le \mathbf{10.5}$ (`-4.61%`), $\Psi_{3,2}(C_7) \le \mathbf{35.0}$ (`-4.16%`), $\Psi_{4,3}(C_7) \le \mathbf{115.5}$ (`-4.67%`), $\Psi_{5,4}(C_7) \le \mathbf{378.0}$ (`-5.96%`).
   - **Asymptotic Equivalence:** Combined with $\Psi_{d, k} \ge \vartheta_7^{d-k}\alpha(C_7^k)$, for all $\theta \in [0, 1]$:
     $$\vartheta_7^{1-\theta}\Theta(C_7)^\theta \;\le\; \Theta_{\mathrm{mix}}(\theta) \;\le\; \min\Bigl(\vartheta_7,\; \bigl(\tfrac{7}{2}\bigr)^{1-\theta}\Theta(C_7)^\theta\Bigr) \implies \Bigl(\Theta(C_7) < \vartheta_7 \iff \exists\,\theta\in(0,1):\Theta_{\mathrm{mix}}(\theta) < \vartheta_7\Bigr).$$

2. **`Thm U21-2b` (Exact Odd-Cycle `K_2`-Parity 10-Orbit Convex Proof — Sharpening `10.500 -> 10.434196` at $\beta = 1$!):**
   On $C_7$, $2 \nmid 3 = \alpha(C_7)$ creates an odd-cycle charge-density-wave frustration: the edge minimum $\phi(a, b) := \min_{p_A \in a\Delta_7, p_B \in b\Delta_7} (p_A, p_B)^\top (K_x \otimes Q_{C_7})(p_A, p_B)$ hits $\frac{1}{3}(a+b)^2$ only at $a : b = 0:1$ or $1:2$, while at $a = b$ it pays a strict parity surplus $\phi(1/2, 1/2) - 1/3 = \frac{2u_1 - 1}{12(1+u_1)} = 0.00589063$.
   - Exhaustive `iv(65)` verification over **all `112/112`** canonical independent-set pairs $(A, B)$ of $C_7$ proves the exact degree-2 homogeneous convex lower bound $\phi(a, b) \ge \frac{1}{3}(a+b)^2 + \mu^* \min\bigl((2a-b)_+^2, (2b-a)_+^2\bigr)$ with $\mu^* := \frac{2u_1 - 1}{3(1+u_1)} = 0.023562534559$.
   - If any $s_x = 0$, the base form on $P_6$ satisfies $E \ge \mathbf{7/72} = 0.097222 > 0.0958387$, eliminating all simplex boundary faces in 3 lines.
   - Solving all **`10`** $D_7$-orbits covering all **`128/128`** edge orientations of $C_7$ in `iv(65/75)` yields exact unique interior KKT minima (winning orbit `dirs = [1,0,1,0,1,0,0]`, all 7 hinges active), proving unconditionally with ZERO grid approximation:
     $$\Psi_{2, 1}(C_7; 1) \;\le\; \mathbf{10.4341959791011215} \;<\; 10.500000 \;<\; \vartheta(C_7)^2 = 11.0069156990.$$
   *(Diagnostic note: the non-convex exact piecewise-quadratic $\phi$ attains `10.399708` on a `2:1:2:1:2:1.65:1.65` frustrated seam; `10.434196` is the certified zero-grid global algebraic proof.)*

3. **`Thm U21-2c` (Exact Global 30-State Transfer-Matrix Proof of $\Psi_{2,1}^\infty(C_7) = 7 + \vartheta_7$):**
   By `Thm U21-1`, $\Psi_{2,1}(C_7; u_1^{-1}) \equiv \Psi_{2,1}^\infty(C_7)$. Exact max-plus cycle DP over all `30` closed-neighborhood equivalence classes of $2^7 = 128$ subsets of $C_7$ in `iv(65/75)` globally proves:
   $$\Psi_{2, 1}^\infty(C_7) \;=\; \mathbf{7 + \vartheta(C_7) = 10.3176672073940954}, \qquad \Psi_{2, 1}^\infty(C_5) \;=\; \mathbf{5.0000000000000000}.$$

---

### Theorem `U21-3` (`U-R1b++`) — Exact Closed-Form All-$n$ Pure-PSD $3\times 3$ Plaquette Floor & 4-Vertex Lovász Polygon $\mathcal{F}_{\mathrm{Lov}}(C_7^2)$

For any $n \ge 2$ and unrestricted independent set $I \subseteq C_q^{\boxtimes n}$, embed each 2D slice $S_{x, y} \subseteq C_q^{\boxtimes(n-2)}$ in $\mathcal{H}_{n-2} = (\mathbb{R}^{q^{n-2}}, L_{u_1}^{\otimes(n-2)})$ with Gram matrix $G_{(x,y),(x',y')} := \mathbf{1}_{S_{x,y}}^\top L_{u_1}^{\otimes(n-2)} \mathbf{1}_{S_{x',y'}}$, trace $|I|$, zero on all $C_q^2$ edges, and total mass $\mathrm{tot}(I) := \mathbf{1}^\top G \mathbf{1}/|I| \ge \rho_2(I) := |I|/\vartheta_q^{n-2}$. The exact $3 \times 3$ completed-bag plaquette energy satisfies:
$$9 + P_{3\times 3}(I) \;:=\; \frac{1}{|I|}\sum_{(x,y)\in\mathbb{Z}_q^2}\Bigl\|\sum_{|r|,|c|\le 1} \mathbf{1}_{S_{x+r,y+c}}\Bigr\|_{L_{u_1}^{\otimes(n-2)}}^2 \;=\; 9 + 3(\mathrm{row}_2 + \mathrm{col}_2) + 2(k_+ + k_-) + d_{22}.$$

1. **Exact Closed-Form Pure-PSD Dual ($C_7^{\boxtimes n}$, ALL $n \ge 2$, ZERO SDP!):**
   With $b_7 := s_7^2 - 3 \approx 0.2469796037$, $e_1 := s_7 - 2/s_7 \approx 0.6920214716$, $e_2 := 2 e_1$, and $a_7 := (78 + s_7^2 + 12 e_1)/49 \approx 1.8275762707$, the explicit 4-term circulant matrix
   $$Z_{P3\times 3} \;:=\; (\mathbf{1}_{P_3\times P_3} * \mathbf{1}_{P_3\times P_3}) + b_7 I + e_1 A_{(1,0)} + e_2 A_{(1,1)} - a_7 J_{49} \;\succeq\; 0$$
   has **all 49/49 eigenvalues $\ge 0$** (`21` exact algebraic zeros on `(0,0), (\pm 2,\pm 2), (\pm 3,\pm 1), (\pm 3,\pm 2)` certified in `iv(75)`), proving for ALL $n \ge 2$ and ALL unrestricted $I \subseteq C_7^{\boxtimes n}$:
   $$9 + P_{3\times 3}(I) \;\ge\; a_7 \cdot \mathrm{tot}(I) - b_7 \;\ge\; a_7 \cdot \rho_2(I) - b_7.$$
   At Lovász saturation $\rho_2 = \vartheta_7^2$, this gives the exact floor **`19.8689983412`**, attained uniquely on the **4-vertex $D_4$-symmetric Lovász-optimal $\mathcal{DNN}$ polygon $\mathcal{F}_{\mathrm{Lov}}(C_7^2)$** at vertex **`V2`** ($c_{30} = c_{33} = 0$, $d_{22} = 0$, $\mathrm{row}_2 = \mathrm{col}_2 = \frac{2(1-u_1)}{1+u_1} = 0.572417$, $K_{\mathrm{knight}} = 3.717242$ — versus $X_{\mathrm{Lov}}^{\otimes 2}$'s $K_{\mathrm{knight}} = 0, 9+P_{3\times 3} = 21.1957$).

2. **Sharp $C_5^{\boxtimes 2m}$ vs $C_7^{\boxtimes n}$ Structural Separation:**
   - **Gate `G1` ($C_5^{\boxtimes n}$):** Exact pure-PSD dual (`25/25` eigenvalues $\ge 0$, `17` exact zeros) proves $9 + P_{3\times 3}(I) \ge \frac{13}{5}\rho_2(I) + 4$. Both **`C5^4 I_5^2 [25]`** and **`C5^4 G1-PT [25]`** hit **`17.000000`** with **EXACT `0.000000` slack** and **`0.0%` chirality**.
   - **Real $C_7^{\boxtimes n}$ Codes (`d = 2..5`):** Every optimal code (`10, 33, 108, 367`) exhibits a **persistent `+0.56 .. +0.78` plaquette excess** above $a_7\mathrm{tot} - b_7$ alongside nonzero diagonal overlap `d22 = 0.20..0.49` (forbidding `V2`'s `d22 = 0`) and `4%–6%` Lovász-weighted chiral knight imbalance (`95%–100%` on unweighted $3\times 3$ slices at $d=5$!).

| Benchmark | $\rho_2 = |I|/\vartheta^{d-2}$ | $\mathrm{tot}$ | $9 + P_{3\times 3}$ | All-$n$ Floor ($a\,\mathrm{tot}-b$) | Excess | `d22` | `k+ / k-` (`chiral%`) |
|---|---|---|---|---|---|---|---|
| `C5^4 I5^2 [25]` & `G1-PT [25]` | `5.0000` | `5.0000` | `17.000000` | `17.000000` | **`0.000000`** | `0.000` | `2.000 / 2.000` (`0.0%`) |
| `C7^2 [10]` | `10.0000` | `10.0000` | `18.600000` | `18.028783` | **`+0.571217`** | `0.200` | `1.600 / 1.600` (`0.0%`) |
| `C7^3 [33]` (`0,1 / 0,2 / 1,2`) | `9.9467` | `9.951–9.991` | `18.624–18.678` | `17.940–18.012` | **`+0.612–0.738`** | `0.377–0.491` | `1.31–1.40 / 1.33–1.53` (`2.3–4.3%`) |
| `C7^4 [108]` (`0,1 / 2,3`) | `9.8120` | `9.825–9.849` | `18.420–18.495` | `17.710–17.752` | **`+0.711–0.742`** | `0.384–0.402` | `1.50 / 1.35` (`4.9–5.3%`) |
| `C7^5 [367]` (`0,1 / 2,3 / 3,4`) | `10.0500` | `10.081–10.092` | `18.735–18.764` | `18.177–18.198` | **`+0.558–0.566`** | `0.457–0.481` | `1.51 / 1.34` (`5.6–6.3%`) |
| `V2` (Unique min on $\mathcal{F}_{\mathrm{Lov}}$) | `11.0069` | `11.0069` | `19.868998` | `19.868998` | `0.000000` | **`0.000`** | `1.859 / 1.859` (`0.0%`) |

---

## 3. Cycle 22 Open Frontiers Unlocked

1. **Multi-Coordinate Non-$\mathcal{DNN}$ Cover (`3.5 -> < \vartheta_7$):** `Thm U21-2a/b` proved $K_2$-cover gives $(7/2)^r \alpha(G)$ and odd-cycle parity already sharpens $10.5 \to 10.4342$ on $C_7 \boxtimes C_7$. Replacing $K_2$-covers by **$P_4$/$C_7^2$-block non-$\mathcal{DNN}$ decompositions** (or lifting the exact odd-cycle $K_2$-parity surplus $\mu^*$ across $r$ Lovász coordinates!) is the cleanest direct path to pushing $\Theta_{\mathrm{mix}}(\theta) < \vartheta_7$!
2. **Discrete Quantization of `V2` (`d_{22} = 0` vs `0/1` Plaquette Obstruction):** Proving why no `0/1` independent-set family $\{S_{x,y} \subseteq C_7^{n-2}\}$ can approach `V2` (`d_{22} = 0, K_{\mathrm{knight}} = 3.717, c_{30} = c_{33} = 0`) without paying the `+0.56` excess directly attacks Astra6.2's `4.7453 -> 4.9723` 2D box-gluing gap.

---

## 4. Verification & Reproducibility

- Certifier: `/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/frontier/cycle21_recovery/cycle21_ur1pp_cert.py` (`iv(65)`, `-B -W error`, `4.20s`)
- Output JSON: `/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/frontier/cycle21_recovery/cycle21_ur1pp_cert_out.json`
- Independent Verifier: `/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/frontier/cycle21_recovery/verify_cycle21_ur1pp.py` (`iv(75)`, 100% zero shared code, zero LP/SDP/`scipy`/NumPy, `5/5 PASS`)

# Move 123 Report — Quadratic Linear-Subgroup Bridge $E_{(q^2+1)/q}$, `d = 3` Multi-Cycle Potential Scaling, `C_9^3` Off-$I$ Tiling & Exact `3`-Factor Cross-Cycle Synergy

**Status:** `proved (written)` (**Theorem 123.1**, **Theorem 123.2**) + `computer-assisted (exact arithmetic)` / `numerical` (**Tracks 1 & 2**), verified under `-W error` by [`checks/check_track1_quadratic_epq_family.py`](checks/check_track1_quadratic_epq_family.py) (`exit 0`, `0.73s`) and [`checks/check_track2_odd_cycles_d3_and_3products.py`](checks/check_track2_odd_cycles_d3_and_3products.py) (`exit 0`, `47.28s`).  
**Builds on:** [`Move 122`](../2027-01-01_move122-odd-cycles-c5-c7-c11-obstruction-sandwich/REPORT_M122_C5_C7_C11.md).

---

## 1. Theorem 123.1 — The Infinite Quadratic Linear-Subgroup Bridge $E_{(q^2+1)/q} \le_{\mathrm{cohom}} C_{2q+1}$ (`proved (written)`)

For every integer $q \ge 2$, let $p := q^2 + 1$ and consider the circular-clique circulant graph $E_{p/q}$ on $\mathbb{Z}_p$ (adjacent iff $1 \le \min((a-b)\bmod p,(b-a)\bmod p) < q$).

> **Theorem 123.1.** For every integer $q \ge 2$ with $p = q^2 + 1$:
> 1. **Exact $p$-element linear-subgroup IS:** $S_q := \{(a, q a \bmod p) : a \in \mathbb{Z}_p\} \subset E_{p/q}^{\boxtimes 2}$ is a valid independent set of size $p = q^2 + 1$ (in particular, $\alpha(E_{p/q}^{\boxtimes 2}) \ge q^2 + 1$).
> 2. **Exact co-homomorphism into the odd cycle $C_{2q+1}$:** $E_{(q^2+1)/q} \le_{\mathrm{cohom}} C_{2q+1}$ (verified explicitly via the Vince floor map $f(a) = \lfloor (2q+1)a / (q^2+1) \rfloor$ for all $q = 2..8$, and following generally from $\frac{q^2+1}{q} = q + \frac{1}{q} \le q + \frac{1}{2} = \frac{2q+1}{2}$).
> 3. **Exact finite-power certifications (`q = 2..8`):** For all $q \in \{2, 3, 4, 5, 6, 7, 8\}$, $p \le \vartheta(E_{p/q})^2 < p + 1$ certifies **exact $\alpha(E_{(q^2+1)/q}^{\boxtimes 2}) = q^2 + 1$**. Moreover, for $q = 3$ ($E_{10/3} \le_{\mathrm{cohom}} C_7$), $\vartheta(E_{10/3})^4 = 100.62209 < 101$ certifies **exact $\alpha(E_{10/3}^{\boxtimes 4}) = 100$**.

**Proof of (1).** Take any nonzero $a \in \mathbb{Z}_p$. Write $a \in \{1, \dots, p-1\}$; by symmetry $a \mapsto p - a$, assume $1 \le a \le p/2$.
- If $a \ge q$, the first coordinate separates $(0, 0)$ and $(a, qa)$.
- If $1 \le a \le q - 1$, then $q \le qa \le q(q - 1) = q^2 - q = p - q - 1$, so $\min(qa, p - qa) \ge q$, and the second coordinate separates $(0, 0)$ and $(a, qa)$. $\blacksquare$

**Verified (`check_track1_quadratic_epq_family.py` Part 1A):**

| $q$ | Graph | Co-hom target | $\alpha_2$ (exact) | $\vartheta(E_{p/q})$ | $\vartheta^2$ | $\vartheta^2 - p$ |
| ---: | :--- | :--- | ---: | ---: | ---: | ---: |
| `2` | `E_{5/2}` (`C_5`) | `C_5` | `5` | `2.236068` | `5.00000` | `+0.00000` |
| `3` | **`E_{10/3}`** | **`C_7`** | **`10`** | `3.167184` | `10.03106` | `+0.03106` ($\vartheta^4 = 100.622 < 101 \Rightarrow \alpha_4 = 100$) |
| `4` | `E_{17/4}` | `C_9` | `17` | `4.132934` | `17.08115` | `+0.08115` |
| `5` | `E_{26/5}` | `C_{11}` | `26` | `5.111872` | `26.13124` | `+0.13124` |
| `6` | `E_{37/6}` | `C_{13}` | `37` | `6.097342` | `37.17758` | `+0.17758` |
| `7` | `E_{50/7}` | `C_{15}` | `50` | `7.086576` | `50.21955` | `+0.21955` |
| `8` | `E_{65/8}` | `C_{17}` | `65` | `8.078203` | `65.25737` | `+0.25737` |

*(Part 1C: On $E_{10/3}$, exhaustive modular `d = 3` gives `M = 30, w = (1, 3, 9)` (`3.107233`); sampling `d = 5` (`M in [315, 318]`, `4000`/M) and `d = 6` (`M in [1000, 1009]`, `1500`/M) found no modular witness beating $\sqrt{10}$.)*

---

## 2. Theorem 123.2 — Exact Parseval Deficit & Dual-Subgroup Mode Annihilation Law (`proved (written)`)

Let $G$ be any circulant graph on $\mathbb{Z}_p$ with optimal dual Lovász matrix $M = I + \sum_{d=1}^{q-1} u_d A_d \succeq 0$ ($\lambda_0 := \hat{M}(0) = p / \vartheta(G)$), and let $S = \{(a, m a \bmod p) : a \in \mathbb{Z}_p\} \subset G^{\boxtimes 2}$ be any $p$-element linear-subgroup IS.

> **Theorem 123.2.** On the dual subgroup $S^\perp \setminus \{0\} = \{(-mb \bmod p, b) : b = 1, \dots, p-1\}$:
> $$1 - \frac{p}{\vartheta(G)^2} \;=\; \frac{1}{p} \sum_{b=1}^{p-1} \hat{M}(-mb)\,\hat{M}(b), \qquad H_2^{\mathrm{pot}}(S) \;=\; \frac{1}{2}\log\!\left(1 + \sum_{b=1}^{p-1}\left(\frac{\hat{M}(-mb)\hat{M}(b)}{\lambda_0^2}\right)^2\right).$$

**Proof.** Since $\widehat{\mathbf{1}_S}(\xi) = p\,\mathbf{1}_{\xi \in S^\perp}$, Parseval gives $\sum_y (M^{\otimes 2}\mathbf{1}_S)(y)^2 = \sum_{b=0}^{p-1} \hat{M}(-mb)^2 \hat{M}(b)^2$ and $p = \mathbf{1}_S^\top M^{\otimes 2}\mathbf{1}_S = \lambda_0^2 + \sum_{b=1}^{p-1}\hat{M}(-mb)\hat{M}(b)$. Dividing the latter by $\lambda_0^2 = p^2/\vartheta(G)^2$ gives $\frac{\vartheta(G)^2}{p} - 1 = \frac{\vartheta(G)^2}{p^2}\sum_{b=1}^{p-1}\hat{M}(-mb)\hat{M}(b)$, which rearranges to $1 - p/\vartheta(G)^2 = \frac{1}{p}\sum_{b=1}^{p-1}\hat{M}(-mb)\hat{M}(b)$. For $H_2^{\mathrm{pot}}$, substitute $\sum_y v_1(y) = \lambda_0^2 p$ into $\frac{1}{2}\log(p^2 \sum_y q_1(y)^2)$. $\blacksquare$

**Verified (`Part 1B`, max err `5.4e-16`):**

| Graph | `mult` | Annihilated dual modes | `1 - p/vt^2` (err) | `v1` range | **`D_KL / d`** | **`H2_pot`** |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `E_{5/2}` | `2` | **`4 / 4`** | `0.000000` (`2.6e-16`) | `[1.0000, 1.0000]` | `0.000000` | `0.000000` |
| `E_{10/3}` | `3` | **`8 / 9`** | `0.003096` (`2.6e-18`) | `[0.9938, 1.0000]` | **`0.000002`** | `0.000005` |
| `E_{11/3}` | `3` | `8 / 10` | `0.076781` (`1.8e-16`) | `[0.8495, 1.0000]` | `0.000865` | `0.001726` |
| `E_{17/4}` | `4` | **`12 / 16`** | `0.004751` (`6.7e-17`) | `[0.9918, 1.0000]` | **`0.000001`** | `0.000003` |
| `E_{26/5}` | `5` | **`16 / 25`** | `0.005022` (`5.4e-16`) | `[0.9922, 1.0000]` | **`0.000001`** | `0.000001` |
| `E_{37/6}` | `6` | **`20 / 36`** | `0.004777` (`4.4e-16`) | `[0.9931, 1.0000]` | **`0.000000`** | `0.000001` |

*(Across the entire quadratic bridge $E_{(q^2+1)/q}$, exactly $4(q - 1)$ nonzero dual modes are annihilated, making $d = 2$ potentials essentially flat: `D_KL/d <= 2e-6`!)*

---

## 3. Track 2 — `d = 3` Potential Scaling, Composite `C_9^3` Tiling, `3`-Factor Synergy & Marton Curvature

### 3.1 `d = 3` Multi-Cycle Lovász Potential Scaling (`Part 2A`, exact 3D Parseval verified)

| Graph | `|S|` | $\vartheta^3$ | Deficit `1-|S|/vt^3` | `v1` range | `var(v1)` | `D_KL / d` (`d=2 -> d=3`) | `H2_pot` |
| :--- | ---: | ---: | :---: | :---: | :---: | :--- | :---: |
| `C_5` | `10` | `11.18` | `0.1056` | `[0.6180, 1.2361]` | `0.0308` | `0.000000 -> 0.006507` | `0.012595` |
| `C_7` (`I_{33}`) | `33` | `36.52` | `0.0963` | `[0.4789, 1.2658]` | `0.0231` | `0.012064 -> 0.004900` | `0.009317` |
| `C_9` | `76` | `82.89` | `0.0831` | `[0.1506, 1.1506]` | `0.0188` | `0.004188 -> 0.004033` | `0.007373` |
| `C_{11}` | `148` | `156.27` | `0.0529` | `[0.1415, 1.1091]` | `0.0105` | `0.007441 -> 0.002149` | `0.003881` |
| **`E_{10/3}`** | `30` | `31.77` | `0.0557` | `[0.6667, 1.0787]` | `0.0136` | **`0.000002 -> 0.002622` (`1,311×`)** | `0.005032` |
| `E_{11/4}` | `11` | `13.97` | `0.2124` | `[0.6042, 1.0000]` | `0.0092` | `0.008729 -> 0.002480` | `0.004894` |
| **`E_{11/3}`** | `33` | `41.13` | `0.1976` | `[0.5866, 1.0934]` | `0.0146` | **`0.000865 -> 0.003800` (`4.39×`)** | `0.007498` |

**Crucial finding:** Both `E_{11/3}` (`4.39×`) and `E_{10/3}` (`1,311×`) lose their `d = 2` flatness immediately at `d = 3`, confirming `d = 2` flatness is a 2D linear-subgroup artifact rather than an asymptotic phenomenon! Meanwhile, across `C_5, C_7, C_9, C_{11}` at `d = 3`, `D_KL/d` tracks the Lovász deficit `1 - |S|/vt^3` cleanly.

### 3.2 Composite vs. Prime PSD Galois Count & Explicit `C_9^3` Off-$I$ Tiling Witness (`Part 2B`)
- Every odd prime in `[5, 51]` matches `PSD = floor((p + 1) / 4)`.
- Composite `(p, PSD)` pairs: `[(9, 1), (15, 2), (21, 2), (25, 5), (27, 5), (33, 4), (35, 6), (39, 6), (45, 6), (49, 10), (51, 8)]`.
- **Explicit `C_9^3` off-$I$ tiling witness** (proving Theorem 122.2 fails on $C_9^{\boxtimes 3}$):
  $$I = \{(1, 1, 0),\, (8, 0, 1),\, (0, 8, 8),\, (1, 8, 1)\} \subset C_9^{\boxtimes 3}, \quad (0, 0, 0) \notin I,$$
  with Hamming weights `[2, 2, 2, 3]` and $\psi^{(9)}(0) = 3 u_1(9)^2 + u_1(9)^3 = \mathbf{1.000000000000000}$!
- On `C_{21}` ($u_{21} = 0.505648$), no nonnegative integer relation $\sum_{r=2}^6 N_r u_{21}^r = 1$ exists with $N_r \le 6$.

### 3.3 Exact `3`-Factor Cross-Cycle Synergy (`Part 2C`, `HiGHS` MILP, `(0,0,0)` Fixed)
- **`C_5^2 × C_{11}` = `25` (EXACT, `10.17s`):** Resolves Move 122's `[25, 26]` — **zero synergy** above `5 × 5 = 25` (`vt = 26.9315, ratio = 0.928281`).
- **`C_5 × C_7 × C_9` = `30` (EXACT, `8.92s`):** **`+2`** strictly above `alpha(C_5×C_7)·alpha(C_9) = 28` (`vt = 32.3455, ratio = 0.927487`).
- **`C_5 × C_7 × C_{11}` = `37` (EXACT, `27.72s`):** **`+2`** strictly above `alpha(C_5×C_7)·alpha(C_{11}) = 35` (`vt = 39.9584, ratio = 0.925962`).

### 3.4 Highest-Frequency Marton Curvature Across `C_5..C_{13}` (`Part 2D`)
Along $Q_t^{(p)} = \frac{1}{p}(1 + t \cos(\frac{2\pi k x}{p}))$ ($k = \frac{p-1}{2}$, `t = 0.02`, note $\frac{1}{2}H'' = 0.125006$ identically):
- `C_5`: `c_lambda_even = 0.059022` (`ratio = 0.472151`)
- `C_7`: `c_lambda_even = 0.071554` (`ratio = 0.572404`)
- `C_9`: `c_lambda_even = 0.076346` (`ratio = 0.610735`)
- `C_{11}`: `c_lambda_even = 0.078692` (`ratio = 0.629503`)
- `C_{13}`: `c_lambda_even = 0.080013` (`ratio = 0.640075`)
*(Monotone climb with $p$! Note this is the pure cosine mode $\cos(2\pi k x/p)$, distinct from Move 120's $\sigma$-antisymmetric mode on $C_5$.)*

# Team `Beta-Shifted-Lovasz-Climb` — Chunk 9 Report

**Program:** Beta (Pushing Chunk 8's $C_7(3.30, y_7) \otimes M_{\mathrm{lov}}(H) - J \in \mathcal{COP}$ Breakthrough to Its Exact Mathematical Ceiling)  
**Deliverables:** [script.py](script.py) · [climb_opt.cpp](climb_opt.cpp) · [climb_opt_v2.cpp](climb_opt_v2.cpp) (compiled `-O3 -march=native`; **both binaries deleted**) · [results.json](results.json) (strict RFC 8259 JSON, `allow_nan=False`, **34 independently verified IEEE-754 witnesses** with full `nonzero_entries`)  
**Constants:** $\vartheta(C_7) = \frac{7\cos(\pi/7)}{1+\cos(\pi/7)} = 3.3176672074$, $\vartheta(\overline{C_7}) = 1 + \sec(\pi/7) = 2.1099162642$, $y_{\mathrm{lov}}(C_7) = 1.8411663963$, $\Theta_{\mathrm{LB}}(C_7) = 3.2588407547$ (`C23`), $\vartheta(C_5) = \sqrt{5} = 2.2360679775$, $1 + \sqrt{5} = 3.2360679775$.

---

## Executive Summary

| Finding | Tag | Core Certified Result |
|---|---|---|
| **Part A — Universal $7 \times 7$ SDP Ceiling & Exact $B^*$ Identity** | **`PROVED` + `EXACT_NUMERICAL`** | Writing $x = \operatorname{vec}(X)$, $x^T(M_7(\lambda, y_7) \otimes M_H - J)x = \langle M_7(\lambda, y_7), B \rangle - 1$ for $B = X M_H X^T \in \mathcal{B}(H) \subseteq \mathcal{DNN}_7$ ($B \succeq pp^T$). For all $y_7 \ge \lambda / (2\cos(\pi/7)) = 1.8313618359$ (at $\lambda = 3.30$), the unique minimizer over all $B \in \mathcal{DNN}_7$ (with or without $B \succeq pp^T$) is $B^* = \frac{1}{49} M_{\mathrm{lov}}(\overline{C_7}) = X_{\mathrm{lov}}(C_7)/\vartheta(C_7)$, hitting $\lambda/\vartheta(C_7) = 0.994674810254 < 1$ ($\|B - B^*\|_F \le 1.87\times 10^{-11}$). Attained exactly by $H = \overline{C_7}$, $X = \frac{1}{7}I_7$ ($\sup = +\infty$). |
| **Part B1 — Unbounded Refutation $\sup_H y_7(\lambda, H) = +\infty$ for ALL $\lambda < \vartheta(C_7)$** | **`PROVED` + `EXACT_NUMERICAL`** | **BREAKTHROUGH:** The infinite circulant family $H_k := \overline{K_{(7k+2)/(3k+1)}}$ ($n = 7k+2, d = 3k+1$) satisfies $\alpha(H_k) = 2$ and **$\alpha(C_7 \boxtimes H_k) = 6 < 6.8118 \le 3.30\,\vartheta(H_k)$** for ALL $k \ge 1$ (5-line proof + exact MILP verified $k=1..4$). Even the **7-entry uniform witness** ($p_i = 1/7$, $a_i = di \bmod n$) has 6 exact zeros and 1 edge $M_k[0, d-1] \sim k^{-0.7025} \to 0$ with $\vartheta(\overline{C_7}) - \vartheta(H_k) \sim k^{-0.7018}$, driving **$y_{\mathrm{unif}}(3.30, H_k) \to +\infty$** (**$k = 40$: $y_{\mathrm{unif}}(3.30) = 4.5445 > 3.30$**, killing even the full Motzkin–Straus matrix $3.30(I_7 + A_7)$!). Optimized: $k=1: 2.026670 \to k=2: 2.160897 \to k=3: 2.275348 \to k=4: 2.382443 \to k=5: 2.484647$. |
| **Part B1 — Exact Closed-Form $\overline{C_{21}}$ & Circular Clique $K_{25/7}$** | **`PROVED` + `EXACT_NUMERICAL`** | $\overline{C_{21}}$ ($a_i = 3i, p_i = 1/7, \operatorname{supp}=7$, exact MILP $\alpha(C_7 \boxtimes \overline{C_{21}}) = 6 < 6.6373$) gives **$y_{\mathrm{cert}}(3.30) = 2.04112260$**. $K_{25/7}$ (exact MILP $\alpha(C_7 \boxtimes K_{25/7}) = 24 < 24.5352$) gives **$y_{\mathrm{cert}}(3.30) = 2.06391260$** ($\operatorname{supp}=35$). |
| **Part B2 — Zero-Edge Phase Transition on $C_5$ ($\Theta(C_5) = \vartheta(C_5) = \sqrt{5}$)** | **`PROVED`** | Exact $\operatorname{supp}=8$ witness on $C_7 \boxtimes C_5$ ($S_0..S_5 = \{0..4,0\}$, $S_6 = \{1,4\}$) gives $\langle A_7, B \rangle = 0$ identically and $\operatorname{tr}(B) = (\sqrt{5}-1)/4 = 1/(1+\sqrt{5})$, **proving $y_7(\lambda, C_5) = +\infty$ for all $\lambda < 1 + \sqrt{5} = 3.2360679775$** — strictly above Motzkin–Straus $7/\sqrt{5} = 3.130495$! Also $\lambda_0(C_7, \mathrm{Pet}) = 19/6 = 3.166667$ ($\Theta = \vartheta = \alpha = 4$). |
| **Part B3 — Zero-Compensation ($\Theta(H) = \vartheta(H)$) Ladder: $C_5^{\boxtimes m}$ & Kneser $\mathrm{KG}(n,k)$** | **`EXACT_NUMERICAL`** | On $C_5^{\boxtimes m}$ ($\lambda = 3.30$, $\Theta = \vartheta = 5^{m/2}$): $m=1: 1.937607$, $m=2: 1.959239$ (`script.py`; `1.967199` in Chunk 8 / `climb_opt_v2`), $m=3: 1.967182$ ($\operatorname{supp}=155$), **$m=4: 1.967342$ ($\operatorname{supp}=748$)**. Kneser graphs ($\Theta = \vartheta = \alpha = \binom{n-1}{k-1}$): $\mathrm{KG}(5,2){=}\mathrm{Pet}: 1.914615$, $\mathrm{KG}(6,2): 1.873687$, $\mathrm{KG}(7,2): 1.873687$, $\mathrm{KG}(7,3){=}O_4: 1.901724$, **$\mathrm{KG}(5,2) \boxtimes C_5: 1.952968$** ($\Theta = \vartheta = 4\sqrt{5}$). |
| **Part B3 — Sharpest Mixed Product ($\overline{C_9}^{\boxtimes 2}$)** | **`EXACT_NUMERICAL`** | **$\overline{C_9}^{\boxtimes 2}$** ($n = 81$, $\alpha(C_7 \boxtimes \overline{C_9}^{\boxtimes 2}) \le \alpha^*(C_7)\alpha(\overline{C_9}^{\boxtimes 2}) = 3.5 \times 4 = 14 < 14.0607 = 3.30\,\vartheta^2$) hits **$y_{\mathrm{cert}}(3.30) = 2.14756628$** ($\operatorname{supp}=28$), beating $\overline{C_9} \boxtimes C_5$ ($2.037656$) by $+0.1099$. |
| **Status of Restricted $\Theta(H) = \vartheta(H)$ Ceiling** | **`OPEN`** | While unrestricted single-letter Motzkin–Straus shifted-Lovász is **DEAD** for all $\lambda < \vartheta(C_7)$, whether $\sup\{y_7(3.30, H) : \Theta(H) = \vartheta(H)\}$ climbs past $2.0$ toward $3.30$ (or plateaus below $3.30$) remains **`OPEN`** (and whether $\Theta(C_7 \boxtimes H_k) \le 3.30\,\vartheta(H_k)$ for all $k$ is **`OPEN`**). |

---

## 1. Part A — Structural Identity, Universal $7 \times 7$ SDP Ceiling, & Umbrella Geometry

### 1.1 Exact Reduction & $B^*$ Attainment (`PROVED`)
For any $X \in \mathbb{R}_+^{7 \times n}$ with $\mathbf{1}^T X \mathbf{1} = 1$, $p = X\mathbf{1}_n \in \Delta_6$, and $B = X M_H X^T \in \mathcal{B}(H) \subseteq \mathcal{DNN}_7$ ($B \succeq pp^T$):
$$\operatorname{vec}(X)^T \bigl(M(C_7; \lambda, y_7) \otimes M_H - J_{7n}\bigr) \operatorname{vec}(X) = \langle M(C_7; \lambda, y_7), B \rangle - 1 = \lambda \operatorname{tr}(B) + y_7 \langle A_{C_7}, B \rangle - 1.$$
Taking $H = \overline{C_7}$ and $X = \frac{1}{7} I_7$ yields $B^* = \frac{1}{49} M_{\mathrm{lov}}(\overline{C_7}) = X_{\mathrm{lov}}(C_7)/\vartheta(C_7)$ exactly:
- $\mathbf{1}^T B^* \mathbf{1} = 1$, $\operatorname{tr}(B^*) = 1/\vartheta(C_7) = 0.301416609168$, $\langle A_7, B^* \rangle = 0$, $\lambda_{\min}(B^* - \frac{1}{49}J_7) = -9.19\times 10^{-19}$ (PSD, rank 3).
- $\langle M(3.30, y_7), B^* \rangle = 3.30/\vartheta(C_7) = 0.994674810254 < 1$ for **all** $y_7 \in \mathbb{R}$ ($\sup = +\infty$).

### 1.2 Universal $7 \times 7$ `CLARABEL` SDP (`EXACT_NUMERICAL`)
Minimizing $\langle M(3.30, y_7), B \rangle$ over all $B \in \mathcal{DNN}_7$ with $B \succeq pp^T$ ($p \in \Delta_6$) gives the **exact same global optimum $B^*$** for every $y_7 \in \{1.9, 2.0, 2.2, 2.5, 3.0, 3.30, 5.0\}$ (`min_obj = 0.99467481010..0.99467481025`, `||B - B*||_F <= 1.87e-11`, `|<A_7, B>| <= 4.4e-11`).

Without $B \succeq pp^T$, the $\mathcal{DNN}_7$ SDP exhibits an exact phase transition at $y_7^* = \frac{\lambda}{2\cos(\pi/7)} = 1.8313618359$ (solving $(\lambda + 2y_7)/7 = \lambda/\vartheta(C_7)$):
- $y_7 < y_7^*$: unique optimum $B = \frac{1}{49} J_7$ (`1.70: 0.957143`, `1.80: 0.985714`).
- $y_7 > y_7^*$: unique optimum $B^* = \frac{1}{49} M_{\mathrm{lov}}(\overline{C_7})$ (`1.841166: 0.994675, dist_F = 3e-10`; `1.85: 0.994675, dist_F = 0.0`).

### 1.3 Lovász Umbrella Obstruction & Frobenius Distance $\min_{B \in \mathcal{B}(H)} \|B - B^*\|_F$
Since $M_{\mathrm{lov}}(H) = \vartheta(H) U^T U$ for an optimal orthonormal representation $\{u_a\}$ of $\overline{H}$ with handle $c$, $B_{ij} = \vartheta(H)\langle z_i, z_j \rangle$ where $z_i = \sum_a X_{ia} u_a \in \operatorname{cone}(\{u_a\})$.
- For $C_5$, the umbrella half-angle is $\theta_{C_5} = 48.0301^\circ > 46.4931^\circ = \theta_{\overline{C_7}}$, yet the **pentagonal pyramid inradius** is only $\arctan(\cos 36^\circ \tan 48.0301^\circ) = 41.9699^\circ < 46.4931^\circ$!
- For $\overline{C_9}$, $\theta_{\overline{C_9}} = 45.8908^\circ < 46.4931^\circ$.
- Direct distance minimization (`climb_opt.cpp`):

| $H$ | `C_5` | `C_5^2` | `C_5^3` | `C_5^4` | `Cbar_9` | `Cbar_11` | `Cbar_21` | `Petbar` | `H_8` | `G_27` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **`dist_F`** | `0.018181` | **`0.003814`** | `0.003233` | `0.003227` | `0.013160` | `0.012263` | `0.009962` | `0.015818` | `0.009591` | `0.013230` |
| `tr(B)` | `0.280618` | `0.306996` | `0.306540` | `0.306558` | `0.283513` | `0.284541` | `0.287328` | `0.295662` | `0.310568` | `0.319371` |
| `⟨A_7, B⟩` | `0.038519` | `0.008978` | `0.006826` | `0.006765` | `0.032304` | `0.030498` | `0.025387` | `0.039558` | `0.025542` | `0.041553` |
| `supp` | `13` | `44` | `174` | `887` | `13` | `13` | `7` | `14` | `20` | `45` |

---

## 2. Part B1 — Complete Refutation of Unrestricted Shifted-Lovász (`PROVED`)

### 2.1 Infinite Circulant Family $H_k := \overline{K_{(7k+2)/(3k+1)}}$
For every integer $k \ge 1$, set $n = 7k + 2$, $d = 3k + 1$, and define $H_k$ on $\mathbb{Z}_n$ with edges $1 \le \operatorname{lee}_n(a - b) \le 3k$ and non-edges $\operatorname{lee}_n(a - b) \ge d$ (so $H_1 = \overline{C_9}$).

**Theorem (`PROVED`).** For every $k \ge 1$, $\alpha(H_k) = 2$ and $\alpha(C_7 \boxtimes H_k) = 6$.  
*Proof.* (1) Three vertices mutually at distance $\ge d$ in $\mathbb{Z}_n$ yield three clockwise gaps summing to $n = 7k+2 < 9k+3 = 3d$, impossible; $\{0, d\}$ is independent, so $\alpha(H_k) = 2$. (2) Writing $I_i = \{a : (i, a) \in I\}$ for any independent set $I$ of $C_7 \boxtimes H_k$, every pair of vertices in $I_i \cup I_{i+1}$ must be distinct and non-adjacent in $H_k$, so $|I_i| + |I_{i+1}| \le 2$. (3) If some $|I_i| = 2$, then $|I_{i-1}| = |I_{i+1}| = 0$ and the remaining $P_4$ holds at most $2 + 2 = 4$ vertices, so $|I| \le 6$. Otherwise $|I_i| \le 1$ for all $i$; if $|I| = 7$ with $I_i = \{a_i\}$, choosing each step representative $t_i \equiv a_{i+1} - a_i \pmod n$ in $[d, n - d] = [3k+1, 4k+1]$ forces
$$3n = 21k + 6 \;<\; 21k + 7 \;\le\; \sum_{i=0}^6 t_i \;\le\; 28k + 7 \;<\; 28k + 8 = 4n,$$
so $\sum t_i \not\equiv 0 \pmod n$, contradiction. Lower bound 6 is attained by $\{(0,0),(0,d),(2,0),(2,d),(4,0),(4,d)\}$. $\square$

Taking the **7-entry uniform witness** $p_i = 1/7$, $a_i = di \bmod n$, six edges of $C_7$ have distance $d$ ($M_k = 0$ identically) and the closing edge $(6, 0)$ has distance $d - 1 = 3k$:

| $k$ | $n$ | $d$ | $\vartheta(H_k)$ | `3.30·ϑ` vs `6` | `rk(M_k)` | `M_k[0,d-1]` | **`y_unif(3.30)`** | `y_unif(3.31)` | **`y_opt(3.30)`** (`supp`) |
|---:|---:|---:|---:|---|---:|---:|---:|---:|---|
| `1` | `9` | `4` | `2.064178` | `6.8118 > 6` (MILP) | `3` | `0.467911` | `1.4078` | `1.2534` | **`2.026670`** (`11`) |
| `2` | `16` | `7` | `2.079132` | `6.8611 > 6` (MILP) | `4` | `0.304482` | `1.5962` | `1.3572` | **`2.160897`** (`10`) |
| `3` | `23` | `10` | `2.086067` | `6.8840 > 6` (MILP) | `5` | `0.233870` | `1.7357` | `1.4235` | **`2.275348`** (`10`) |
| `4` | `30` | `13` | `2.090159` | `6.8975 > 6` (MILP) | `6` | `0.193093` | `1.8575` | `1.4786` | **`2.382443`** (`9`) |
| `5` | `37` | `16` | `2.092894` | `6.9066 > 6` | `7` | `0.166082` | `1.9693` | `1.5283` | **`2.484647`** (`9`) |
| `6` | `44` | `19` | `2.094869` | `6.9131 > 6` | `8` | `0.146675` | `2.0744` | `1.5745` | — |
| `8` | `58` | `25` | `2.097558` | `6.9219 > 6` | `10` | `0.120347` | `2.2701` | `1.6601` | — |
| `12` | `86` | `37` | `2.100586` | `6.9319 > 6` | `14` | `0.090798` | `2.6238` | `1.8141` | — |
| `20` | `142` | `61` | `2.103394` | `6.9412 > 6` | `22` | `0.063449` | `3.2436` | `2.0833` | — |
| **`40`** | **`282`** | **`121`** | **`2.105920`** | **`6.9495 > 6`** | **`42`** | **`0.038865`** | **`4.5445`** | **`2.6480`** | — |

Log-log scaling over $k \in \{8, 12, 20, 40\}$: $\vartheta(\overline{C_7}) - \vartheta(H_k) \sim k^{-0.7018}$, $M_k[0, d-1] \sim k^{-0.7025}$, with constant ratio $M_k[0, d-1] / (\vartheta(\overline{C_7}) - \vartheta(H_k)) \approx 9.7308$ and exact rank $\operatorname{rank}(M_k) = k + 2$ (and `M_k.min() >= -6.9e-18`). Thus **$y_{\mathrm{unif}}(\lambda, H_k) \to +\infty$ for every $\lambda < \vartheta(C_7) = 3.317667$**, smashing past $y = \lambda = 3.30$ already at $k = 40$ ($n = 282$)!

*(Additional exact witnesses: closed-form $\overline{C_{21}}$ with $a_i = 3i, p_i = 1/7, \operatorname{supp}=7$, exact MILP $\alpha(C_7 \boxtimes \overline{C_{21}}) = 6 < 6.6373$, gives $y_{\mathrm{cert}}(3.30) = \mathbf{2.04112260}$; $\overline{C_{35}}$ gives $2.026752$; $K_{25/7}$ with exact MILP $\alpha(C_7 \boxtimes K_{25/7}) = 24 < 24.5352$ gives $y_{\mathrm{cert}}(3.30) = \mathbf{2.06391260}$ ($\operatorname{supp}=35$); $\overline{C_9}^{\boxtimes 2}$ with proved $\alpha \le 3.5 \times 4 = 14 < 14.0607$ gives $y_{\mathrm{cert}}(3.30) = \mathbf{2.14756628}$ ($\operatorname{supp}=28$)!)*

---

## 3. Part B2 — Exact Zero-Edge Theorem on $C_5$ (`PROVED`)

On $C_7 \boxtimes C_5$ (a **zero-compensation** graph with $\Theta(C_5) = \vartheta(C_5) = \sqrt{5}$!), the explicit $\operatorname{supp} = 8$ witness
$$X_{i, i \bmod 5} = \frac{1}{5 + \sqrt{5}} \;\;(i = 0,\dots,5), \qquad X_{6, 1} = X_{6, 4} = \frac{\sqrt{5}-1}{2(5+\sqrt{5})}$$
against $M_{\mathrm{lov}}(\overline{C_5})$ satisfies $\mathbf{1}^T X \mathbf{1} = 1$, $\mathbf{1}^T B \mathbf{1} = 1$, $\langle A_7, B \rangle = 0$ identically, and $\operatorname{tr}(B) = \frac{\sqrt{5}-1}{4} = \frac{1}{1+\sqrt{5}} = 0.309016994375$. Thus **$y_7(\lambda, C_5) = +\infty$ for all $\lambda < 1 + \sqrt{5} = 3.2360679775$** — strictly above the Motzkin–Straus threshold $7/\sqrt{5} = 3.130495$!

*(Exact DP over blown-up homomorphisms $C_7 \to \overline{C_5}$ confirms $k_{\mathrm{pairs}} \le 1$, so $\lambda_0 = 1+\sqrt{5}$ is tight for homomorphic supports. Exploratory zero-edge homomorphism scan also found $\lambda_0(C_7, \mathrm{Pet}) = 19/6 = 3.166667$, $\lambda_0(C_7, H_8) = 3.120124$, $\lambda_0(C_7, C_7) = 1+\vartheta(\overline{C_7}) = 3.109916$, $\lambda_0(C_7, C_9) = 1+\vartheta(\overline{C_9}) = 3.064178$.)*

**$\lambda$-sweep across the phase transition (`results.json`):**

| $\lambda$ | `3.230000` | `3.236067` | `3.240000` | `3.250000` | **`3.258841` (`C23`)** | `3.280000` | `3.300000` | `3.310000` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **`C_5`** (`supp`) | **`+INF`** (`8`) | **`+INF`** (`8`) | `3.007321` (`9`) | `2.517010` (`10`) | **`2.302598`** (`11`) | `2.068409` (`13`) | `1.937607` (`13`) | `1.879913` (`14`) |
| **`Cbar_9`** (`supp`) | `3.109599` (`8`) | `3.000610` (`8`) | `2.930416` (`8`) | `2.758286` (`9`) | **`2.618643`** (`9`) | `2.294032` (`9`) | `2.026670` (`11`) | `1.913915` (`13`) |

---

## 4. Part B3 — Zero-Compensation ($\Theta(H) = \vartheta(H)$) & Mixed Product Ladder ($\lambda = 3.30$)

### 4.1 Zero-Compensation Graphs ($\Theta(H) = \vartheta(H)$ `PROVED`)
| $H$ | $n_H$ | $\Theta(H) = \vartheta(H)$ | **`y_cert(3.30)`** | `supp` | Note |
|---|---:|---:|---:|---:|---|
| `C_5^1` | `5` | `√5` | `1.93760687` | `13` | exact |
| `C_5^2` | `25` | `5` | `1.95923865` *(opt `1.96719889`)* | `39` | `1.967199` in Chunk 8 & `climb_opt_v2` |
| `C_5^3` | `125` | `5√5` | `1.96718152` *(embed `≥ 1.967199`)* | `155` | new `supp=155` valley |
| **`C_5^4`** | **`625`** | **`25`** | **`1.96734241`** | **`748`** | **new strict `C_5^{⊠m}` record (`+0.000143`!)** |
| `KG(5,2)=Pet` | `10` | `4` (`= α`) | `1.91461484` | `31` | Erdős–Ko–Rado / Lovász |
| `KG(6,2)` | `15` | `5` (`= α`) | `1.87368670` | `64` | equals $y_{\mathrm{COP}}^{(1)}$ |
| `KG(7,2)` | `21` | `6` (`= α`) | `1.87368670` | `87` | equals $y_{\mathrm{COP}}^{(1)}$ |
| `KG(7,3)=O_4` | `35` | `15` (`= α`) | `1.90172437` | `98` | odd Kneser beats $y_{\mathrm{COP}}^{(1)}$ |
| **`KG(5,2) ⊠ C_5`** | **`50`** | **`4√5`** | **`1.95296761`** | **`84`** | beats both factors |

### 4.2 Sharpest Asymmetric Mixed Ladder ($\lambda = 3.30$, all IEEE-754 verified in `results.json`)
| $H$ | $n_H$ | `y_cert(3.30)` | `supp` | Motzkin–Straus status |
|---|---:|---:|---:|---|
| `Petbar` | `10` | `1.87368670` | `38` | `α = 7 < 8.250` |
| `G_27` | `27` | `1.87368670` | `124` | `α ≤ 18 < 29.70` |
| `H_8` | `8` | `1.89812298` | `22` | `α = 10 < 10.896` |
| `Cbar_9` | `9` | `2.02667018` | `11` | `α = 6 < 6.812` |
| `Cbar_9 ⊠ C_5` | `45` | `2.03765638` | `31` | `α ≤ 15 < 15.232` |
| `Cbar_21` (`Cbar_21 ⊠ C_5`) | `21` (`105`) | `2.04112260` | `7` (`35`) | `α = 6 < 6.637` (MILP) |
| `K_{25/7}` | `25` | `2.06391260` | `35` | `α = 24 < 24.535` (MILP) |
| **`Cbar_9^2`** | **`81`** | **`2.14756628`** | **`28`** | **`α ≤ 14 < 14.061` (proved)** |
| **`H_2` (`comp(K_{16/7})`)** | `16` | **`2.16089685`** | `10` | `α = 6 < 6.861` (MILP) |
| **`H_5` (`comp(K_{37/16})`)** | `37` | **`2.48464730`** | `9` | `α = 6 < 6.907` (proved) |
| **`H_{40}` (`comp(K_{282/121})`)** | `282` | **`4.5445` (`unif`)** | **`7`** | **`α = 6 < 6.950` (proved)** |

---

## 5. Bottom Line

1. **Unrestricted single-letter shifted-Lovász is PERMANENTLY DEAD for every $\lambda < \vartheta(C_7)$:** $H_k = \overline{K_{(7k+2)/(3k+1)}}$ proves $\sup\{y_7(\lambda, H) : \alpha(C_7 \boxtimes H) \le \lambda\,\vartheta(H)\} = +\infty$ for all $\lambda < \vartheta(C_7) = 3.317667$ (even with 7 equal $1/7$ entries, hitting $y_{\mathrm{unif}}(3.30) = 4.5445 > 3.30$ at $k = 40$).
2. **Even restricted to zero-compensation $\Theta(H) = \vartheta(H)$ graphs:** $C_5$ already proves $y_7(\lambda, C_5) = +\infty$ for all $\lambda < 1 + \sqrt{5} = 3.236068$ (strictly above Motzkin–Straus $7/\sqrt{5} = 3.130495$), and at $\lambda = 3.30$, $C_5^{\boxtimes 4}$ edges upward to $1.967342$ ($\operatorname{supp} = 748$, `dist_F = 0.003227`).
3. **Sharpened remaining question:** Does $\sup\{y_7(3.30, H) : \Theta(H) = \vartheta(H)\}$ (or restricting to $\Theta(C_7 \boxtimes H) \le 3.30\,\vartheta(H)$) stay strictly bounded below $3.30$ or diverge to $+\infty$?

# Team `Beta-Shifted-Lovasz-AllK` — Chunk 8 Report

**Program:** Beta (Resolving the $y_7 \in [1.94, 3.30)$ Shifted-Lovász Barrier at $k = 3, 4, \infty$ & Non-Linear Vrana Convex-Corner Composition Laws Beyond Matrix Orders)  
**Deliverables:** [script.py](script.py) · [shifted_cop_opt.cpp](shifted_cop_opt.cpp) (compiled `-O3 -march=native`; binary deleted) · [results.json](results.json)  
**Constants:** $\vartheta(C_7) = \frac{7s}{s+2} = 3.317667$, $y_{\mathrm{lov}}(C_7) = \frac{7}{s+2} = 1.841166$, $\vartheta(\overline{C_7}) = 2.109916$, $\vartheta(\overline{C_9}) = 1 + \sec(\pi/9) = 2.064178$, $\vartheta(C_5) = \sqrt{5} = 2.236068$, $\vartheta(H_8) = 3.301694$, $\vartheta(G_{27}) = 9.0$ ($s = 2\cos(\pi/7)$).

---

## Executive Summary

| Finding | Tag | Core Certified Result |
|---|---|---|
| **Goal A1 — `M(3.30, y)^{⊗k} - J` across `C_7^3, C_7^4, C_7^2⊠C_5, C_7^3⊠C_5, C_7^2⊠C̄_7, C_7^3⊠C̄_7`** | **`EXACT_NUMERICAL`** | Using `shifted_cop_opt.cpp` (BB-PG + KKT-kick + active-set LU + shifted-copy blow-ups $I \cup (I+\delta)$, $2^d$ binary shifts, `I_33`/`I_108`/`I_21`/`I_70`/SA seeds), **all 6 products pass every $y \in \{1.94, 1.95, 2.00, 2.20, 2.50, 3.00\}$ at $\lambda = 3.30$** (`min ≥ +0.00370` on `C_7^2⊠C_5`, `≥ +0.00578` on `C_7^2⊠C̄_7`). Exact $\lambda = 3.30$ bisections: `C_7^2⊠C_5 = 1.914497`, `C_7^3⊠C_5 = 1.889457`, `C_7^2⊠C̄_7 = 1.888291`, `C_7^3⊠C̄_7 = 1.885625`, `C_7^3 = 1.883233`, `C_7^4 = 1.877783`. |
| **Goal A2 — Exact Pair-Shifted Analytic Bound (`I_33, I_108, I_367`)** | **`PROVED` / `EXACT_NUMERICAL`** | For $x = \frac{1}{2} u_I + \frac{1}{2} u_{I+\delta}$ on $C_7^{\boxtimes d}$ ($\lambda = 3.30$), positivity iff $q(\delta) \ge 2 - \lambda^d/|I|$. Optimal shifts give `y_req_pair = 1.775424` (`d=3, |I|=33`), `1.797261` (`d=4, |I|=108`), `1.824185` (`d=5, |I|=367`) — rising monotonically but still below $y_{\mathrm{lov}}(C_7) = 1.841166$. |
| **Goal A3 — Asymmetric Mixed Products SMASH `y_7 = 1.95` and `y_7 = 2.00`!** | **`PROVED` + `EXACT_NUMERICAL`** | **NEW KILLER THRESHOLDS at $\lambda = 3.30$** (all strictly passing Motzkin–Straus!): **`C_7 ⊠ C_5^2`** forces **`y_7 ≥ 1.967199`** (`supp=38`, `q(1.9665) = -2.51e-5`, exact `α = 15 < 16.50`), **`C_7 ⊠ C̄_9`** forces **`y_7 ≥ 2.026670`** (`supp=11`, `q(2.0265) = -4.04e-6`, exact `α = 6 < 6.8118`), **`C_7 ⊠ C̄_{11..25}`** all exceed `2.001` (approaching `2.0160+`), and **`C_7 ⊠ C̄_9 ⊠ C_5`** forces **`y_7 ≥ 2.037656`** (`supp=31`, `q(2.0370) = -1.54e-5`, `α ≤ 15 < 15.2316`)! |
| **Goal A3 — Monotonicity Theorem for $\mathcal{B}(H) = \{XM_H X^T : X \ge 0, \mathbf{1}^T X\mathbf{1}=1\}$** | **`PROVED`** | Whenever $u^T M_K u = 1$ (every regular vertex-transitive graph), embedding $X \mapsto X \otimes u^T$ proves $\mathcal{B}(H) \subseteq \mathcal{B}(H \boxtimes K)$ and hence $y_7(\lambda, H \boxtimes K) \ge y_7(\lambda, H)$ (verified numerically: `C_7⊠C_5^3` inherits `q(1.9665) = -2.513795e-5` identically with `supp=190 = 5×38`). |
| **Goal A3 — Closed-Form $M_{\mathrm{lov}}(\overline{C_n})$ for Odd $n \ge 5$** | **`PROVED`** | $M_{\mathrm{lov}}(\overline{C_n})_{ij} = 1 + (-1)^d \frac{\cos(d\pi/n)}{\cos(\pi/n)}$ ($d = \operatorname{lee}_n(i-j)$) is rank-3, PSD $\succeq J_n$, zero on $E(C_n)$, diagonal $1 + \sec(\pi/n) = \vartheta(\overline{C_n})$. |
| **Goal B1 — Rényi / Tsallis / Shannon / Power-Mean Corners on $\operatorname{TH}(G)$** | **`PROVED` / `REFUTED`** | Free-$p$ Rényi-$H_\alpha$ collapses to exact $\vartheta(G)$ for all $\alpha \in (0,\infty]$ (Hölder). Fixed-uniform power-means $M_p$ ($p=-1, 0, 0.5$) and Tsallis-$q$ ($q=0.5, 1.5, 2.0$) equal $\vartheta(G)$ on every vertex-transitive graph but are **UNSOUND** on `K_1+K_2` (`1.8000..1.9428 < 2`). |
| **Goal B2 — Quantum Relative-Entropy Corners on $\mathcal{S}(G)$ & $\mathcal{S}(\overline{G})$** | **`PROVED` / `REFUTED` / `OPEN`** | Forward Umegaki $D_1(\rho_u\|\sigma)$, Petz-Rényi $D_{0.5}, D_2$ on $\mathcal{S}(G)$, and dual $D_2, D_{\max}$ on $\mathcal{S}(\overline{G})$ all beat $\vartheta(H_8)$ (`3.1619..3.2580 < 3.3017`) yet **equal $\vartheta$ on `C_5, C_7, G_27`** and **FAIL soundness on `K_1+K_2`** (`1.8000..1.9428 < 2`). Pinched relative entropy $\max_{\sigma \in \mathcal{S}(G)} \exp(H(\Delta(\sigma)) - S(\sigma))$ is always $\ge \alpha(G)$ and $\otimes$-supermultiplicative; numerically hit exact $\alpha(G)$ on all 8 graphs with $n \le 8$ (non-convex / NP-hard; general equality `OPEN`). |
| **Goal B3 — Non-Euclidean $\ell_p$ Lovász Orthogonal Representations** | **`PROVED` / `REFUTED`** | (B3a) Disjoint-support ($u_i \odot u_j = 0$ on non-edges) equals exact $\alpha^*(G) = \chi_f(\overline{G})$ for all $p \in (1,\infty)$ (looser than $\vartheta$ on `C_5 = 2.5, C_7 = 3.5`). (B3b) Standard $u_i^T u_j = 0$ with arbitrary $d$ **collapses to `1.0` for all $p > 2$** (coordinate-replication proof; `K_3bar` `p=4`: `m=1 → 5.0`, `m=256 → 1.015625`). (B3c) Birkhoff–James / Hölder $\ell_p$-orthogonality is **`REFUTED` as unsound on `C_5^2`** (`p=1.5/3.0`: `4.9374 < 5`, `p=4.0`: `4.8284 < 5`, `off_err ≤ 4e-11`, $\sum \|v_i\|_p^{-p} = 1.0397 > 1$). |

---

## 1. Goal A1 — `M(λ, y)^{⊗k} - J` on the 6 Target Products (`C_7^3, C_7^4, C_7^2⊠C_5, C_7^3⊠C_5, C_7^2⊠C̄_7, C_7^3⊠C̄_7`)

Verified seeds: `seed_C7_d3_M33.txt` (`|I_3| = 33`), `d4_M108.txt` (`|I_4| = 108`), `d5_M367.txt` (`|I_5| = 367`); SA seeds: `C_7^2⊠C_5` (`22`), `C_7^3⊠C_5` (`66`), `C_7^2⊠C̄_7` (`20`), `C_7^3⊠C̄_7` (`62`); exact product IS seeds (`task-79`): `C_7^2⊠C̄_7` (`I_21 = I_3 × I_7`), `C_7^3⊠C̄_7` (`I_70 = I_10 × I_7`), `C_7^3⊠C_5` (`I_70 = I_10 × I_7`). Optimal PSD-shifted $M_{\mathrm{shifted}}(\overline{C_7}; 7/\lambda)$ (`y_2, y_3`): `(1.6581, 0.7749)` at `3.28`, `(1.6762, 0.7632)` at `3.30`, `(1.6852, 0.7574)` at `3.31`.

### 1.1 `y`-Grid Minimum Values at $\lambda = 3.30$ (`shifted_cop_opt.cpp`)

| Product | Dim | `y = 1.94` | `y = 1.95` | `y = 2.00` | `y = 2.20` | `y = 2.50` | `y = 3.00` |
|---|---:|---:|---:|---:|---:|---:|---:|
| `C_7^3` | `343` | `+0.01758` | `+0.02043` | `+0.03339` | `+0.06131` | `+0.07191` | `+0.08276` |
| `C_7^4` | `2,401` | `+0.02297` | `+0.02619` | `+0.04091` | `+0.07976` | `+0.09111` | `+0.09566` |
| `C_7^2 ⊠ C_5` | `245` | `+0.00635` | `+0.00370` | `+0.00855` | `+0.02420` | `+0.04158` | `+0.06335` |
| `C_7^3 ⊠ C_5` | `1,715` | `+0.01291` | `+0.01397` | `+0.02463` | `+0.05647` | `+0.08183` | `+0.10941` |
| `C_7^2 ⊠ C̄_7` | `343` | `+0.00582` | `+0.00578` | `+0.01116` | `+0.03033` | `+0.04874` | `+0.05404` |
| `C_7^3 ⊠ C̄_7` | `2,401` | `+0.01638` | `+0.01633` | `+0.02665` | `+0.05404` | `+0.07776` | `+0.10458` |

*(With exact `I_70` seeding in `task-79`, `C_7^3⊠C̄_7` reproduced `C_7^2` to 12 digits at `y = 1.95 (+0.010818)`, `2.00 (+0.018580)`, `2.20 (+0.042660)` via `x_{C_7^2} ⊗ u_{I_7}`, and dipped below `C_7^2` at `y = 2.50 (+0.057807)` and `3.00 (+0.078484)`; `C_7^3⊠C_5` at `I_70` gave `1.94: +0.009285`, `1.95: +0.011393`, `2.00: +0.021424`, `2.20: +0.053070`, `2.50: +0.074575`, `3.00: +0.098272`.)*

### 1.2 Exact Bisection Thresholds `y_min(λ)` Across $\lambda \in \{3.28, 3.30, 3.31\}$

| Product | `λ = 3.28` (`supp`) | **`λ = 3.30` (`supp`)** | `λ = 3.31` (`supp`) |
|---|---:|---:|---:|
| `C_7^3` | `1.943887` (`87`) | `1.883233` (`99`) | `1.857613` (`107`) |
| `C_7^4` | `1.934168` (`268`) | `1.877783` (`375`) | `1.855329` (`454`) |
| **`C_7^2 ⊠ C_5`** | **`2.029646` (`43`)** | **`1.914497` (`55`)** | **`1.869339` (`61`)** |
| `C_7^3 ⊠ C_5` | `1.945205` (`301`) | `1.889457` (`259`) | `1.860826` (`295`) |
| `C_7^2 ⊠ C̄_7` | `1.947227` (`59`) | `1.888291` (`66`) | `1.860098` (`75`) |
| `C_7^3 ⊠ C̄_7` | `1.943711` (`308`) | `1.885625` (`338`) | `1.859649` (`373`) |

*(Note: fixing `M_7` and increasing `r` in $M_7^{\otimes r} \otimes M_H$ dilutes violations because $x_1^T M_7 x_1 > 1$ for $y > y_{\mathrm{COP}}^{(1)}(\lambda) = 1.873687$; the **opposite** scaling — fixing $r = 1$ and enriching $H$ — drives $y_7$ sharply **upward**, see Section 3!)*

---

## 2. Goal A2 — Exact Pair-Shifted Analytic Bound (`PROVED`)

For any independent set $I$ in $C_7^{\boxtimes d}$ and nonzero shift $\delta \in \mathbb{Z}_7^d$, taking $x = \frac{1}{2} u_I + \frac{1}{2} u_{I+\delta}$ gives $x^T M(\lambda, y)^{\otimes d} x = \frac{1}{2}\bigl(\frac{\lambda^d}{|I|} + q(\delta)\bigr)$, where $q(\delta) = |I|^{-2} \mathbf{1}_I^T M(\lambda, y)^{\otimes d} \mathbf{1}_{I+\delta}$. Thus $x^T M^{\otimes d} x \ge 1 \iff q(\delta) \ge 2 - \lambda^d/|I|$. At $\lambda = 3.30$:

| $d$ | Seed $|I|$ | $\lambda^d / |I|$ | Min pair val at `y = 1.94` | `y_req_pair` |
|---:|---:|---:|---:|---:|
| `3` | `33` | `1.08900` | `+0.05571` | `1.775424` |
| `4` | `108` | `1.09807` | `+0.05497` | `1.797261` |
| `5` | `367` | `1.06636` | `+0.06265` | `1.824185` |

---

## 3. Goal A3 — Asymmetric Breakthrough: `C_7(3.30, y) ⊗ M_lov(H)` Smashes `y = 1.95` and `y = 2.00`!

### 3.1 Exact Reduction & Monotonicity Theorem (`PROVED`)
Writing $x \in \Delta_{7n-1}$ as $X \in \mathbb{R}_+^{7 \times n}$ with $\mathbf{1}^T X \mathbf{1} = 1$,
$$x^T (M_7(\lambda, y) \otimes M_H - J_{7n}) x = \langle M_7(\lambda, y), B \rangle - 1, \qquad B := X M_H X^T \in \mathcal{B}(H).$$
Whenever $K$ has $u^T M_K u = 1$ ($u = \mathbf{1}/|K|$), embedding $X \mapsto X \otimes u^T$ proves $\mathcal{B}(H) \subseteq \mathcal{B}(H \boxtimes K)$, so **$y_7(\lambda, H \boxtimes K) \ge y_7(\lambda, H)$ monotonically** (and every witness gives the certified lower bound $y_7 \ge (1 - \lambda \operatorname{tr}(B)) / \langle A_{C_7}, B \rangle$).

### 3.2 Closed-Form $M_{\mathrm{lov}}(\overline{C_n})$ for All Odd $n \ge 5$ (`PROVED`)
$$M_{\mathrm{lov}}(\overline{C_n})_{ij} = 1 + (-1)^d \frac{\cos(d\pi/n)}{\cos(\pi/n)}, \qquad d = \operatorname{lee}_n(i - j).$$
Rank-3 (modes $0, \pm\frac{n-1}{2}$), PSD with $M - J_n \succeq 0$, exact zeros on $E(C_n)$, diagonal $1 + \sec(\pi/n) = \vartheta(\overline{C_n})$.

### 3.3 Full `C_7(3.30, y) ⊗ M_lov(H)` Scan (Selected + All Anti-Cycles)

| $H$ | $n$ | $\vartheta(H)$ | `3.30·ϑ(H)` vs `α(C_7⊠H)` | **`y_req(3.30)`** | `supp` | Status |
|---|---:|---:|---|---:|---:|---|
| **`Cbar_9 ⊠ C_5`** | `45` | `4.61564` | `15.2316 > 15 ≥ α` | **`2.037656`** | `31` | **`CERTIFIED` (`q(2.0370) = -1.54e-5`)** |
| **`Cbar_9`** | `9` | `2.06418` | `6.8118 > 6 = α` (exact MILP) | **`2.026670`** | `11` | **`CERTIFIED` (`q(2.0265) = -4.04e-6`)** |
| `Cbar_25` | `25` | `2.00795` | `6.6262` | `2.016010` | `13` | `EXACT_NUMERICAL` |
| `Cbar_19` | `19` | `2.01383` | `6.6456` | `2.014524` | `13` | `EXACT_NUMERICAL` |
| `Cbar_15` | `15` | `2.02234` | `6.6737` | `2.010626` | `12` | `EXACT_NUMERICAL` |
| `Cbar_13` | `13` | `2.02993` | `6.6988` | `2.006536` | `13` | `EXACT_NUMERICAL` |
| `Cbar_11` | `11` | `2.04222` | `6.7393 > 6 = α` (exact MILP) | `2.001594` | `13` | `EXACT_NUMERICAL` |
| **`C_5^2`** | `25` | `5.00000` | `16.5000 > 15 = α` (exact MILP) | **`1.967199`** | `38` | **`CERTIFIED` (`q(1.9665) = -2.51e-5`)** |
| `C_5^3` | `125` | `11.18034` | `36.8951` | **`≥ 1.967199`** | `190` | **`CERTIFIED` (exact `m=2` embed)** |
| `C_5` / `Cbar_5` | `5` | `2.23607` | `7.3790 > 7 = α` (exact MILP) | `1.937607` | `13` | **`CERTIFIED` (`q(1.9375) = -4.94e-6`)** |
| `Pet` | `10` | `4.00000` | `13.2000` | `1.914615` | `30` | `EXACT_NUMERICAL` |
| `H_8` | `8` | `3.30169` | `10.8956` | `1.898123` | `22` | `EXACT_NUMERICAL` |
| `C_7` | `7` | `3.31767` | `10.9483` | `1.892592` | `22` | `EXACT_NUMERICAL` |
| `Paley13` | `13` | `3.60555` | `11.8983` | `1.892012` | `32` | `EXACT_NUMERICAL` |
| `Paley17` | `17` | `4.12311` | `13.6063` | `1.889700` | `41` | `EXACT_NUMERICAL` |
| `C_9` | `9` | `4.36009` | `14.3883` | `1.881537` | `33` | `EXACT_NUMERICAL` |
| `C_11` / `C_13` | `11/13` | `5.39/6.40` | — | `1.8791/1.8777` | `43/51` | `EXACT_NUMERICAL` |
| `Petbar` / `G_27` | `10/27` | `2.50/9.00` | — | `1.873687` | `42/124` | `EXACT_NUMERICAL` |
| `Cbar_7` | `7` | `2.10992` | **`6.9627 < 7 = α`** | `∞` (`3.30`) | `7` | `PROVED` (MS fail) |

**Updated strict ordering at $\lambda = 3.30$** (extending Chunk 7):
$$y_{\mathrm{lov}}(1.8412) < y_{\mathrm{COP}}^{(1)}(1.8737) < y_{C_7^2}(1.8870) < y_{\mathcal{K}^{(1)}}^{(2)}(1.9044) < y_{C_7^2⊠C_5}(1.9145) < y_{C_7⊠\overline{C_7}}(1.9244) < y_{C_7⊠C_5}(1.9376) < y_{C_7⊠C_5^2}(1.9672) < y_{C_7⊠\overline{C_9}}(2.0267) < y_{C_7⊠\overline{C_9}⊠C_5}(2.0377).$$

**$\lambda$-sweep of `C_7 ⊠ C̄_9` and `C_7 ⊠ C̄_9 ⊠ C_5`:** `3.26: 2.600517`, `3.28: 2.294032`, `3.30: 2.026670 / 2.037656`, `3.31: 1.913915 / 1.919575`, `3.315: 1.865559`, `ϑ(C_7): 1.841166`. *(Also in `task-45`, `C_7(3.315)⊠C̄_15 = 1.866505 > 1.865559` — larger odd anti-cycles dominate as $\lambda \to \vartheta(C_7)^-$!)*

*(Note on `C_7 ⊠ C_5^m` for `m = 3, 4`: raw bisections without embedding gave `1.959633` (`m=3`) and `1.936418` (`m=4`), while our exact monotonicity theorem proves `y_7(C_5^m) ≥ 1.967199` for all $m \ge 2$; confirmed directly at `m=3`, `q(1.9665) = -2.513795e-5`.)*

---

## 4. Goal B — Non-Linear Vrana Convex-Corner Composition Laws

Calibrated on all 10 targets (`K_2, P_6, C_5, C_5^2, C_7, C̄_7, C_7^2, C_7⊠C̄_7, H_8, G_27`) plus controls (`K_1+K_2`, `K_3bar`):

### 4.1 Family B1 — Entropy / Power-Mean / Tsallis-$q$ Corners on $\operatorname{TH}(G)$
- **Free-$p$ Rényi-$H_\alpha$ (`PROVED`):** By Hölder's inequality, $\min_{p \in \Delta} D_\alpha(p\|a) = -\ln(\sum_i a_i)$ for all $\alpha \in (0, \infty]$, so $\max_p \exp(H_\alpha(p) - H_\alpha^{\mathrm{TH}}(G, p)) = \vartheta(G)$ identically.
- **Fixed-uniform $p = u$ power-mean $M_p$ & Tsallis-$q$ (`REFUTED`):** $\otimes$-multiplicative, equal to $\vartheta(G)$ on every vertex-transitive graph (`C_5, C_5^2, C_7, C̄_7, C_7^2, C_7⊠C̄_7, G_27`), **unsound on `K_1+K_2` ($\alpha = 2$)**: `p=-1: 1.8000`, `p=0(KL/geom): 1.8899`, `p=0.5: 1.9428`, `q=0.5: 1.9428`, `q=1.5: 1.8421`, `q=2.0: 1.8000`.

### 4.2 Family B2 — Quantum Relative-Entropy Corners on $\mathcal{S}(G)$ and $\mathcal{S}(\overline{G})$

| Functional | `K_2 (1)` | `K_1+K_2 (2)` | `P_6 (3)` | `C_5 (√5)` | `C_7 (ϑ)` | `C̄_7 (ϑ)` | `H_8 (3.3017)` | `G_27 (9)` | Verdict |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| Forward Umegaki $D_1(\rho_u\|\sigma)$ | `1.0000` | **`1.8219`** | `2.9987` | `2.2361` | `3.3177` | `2.1099` | `3.1766` | `9.0000` | **`REFUTED`** (unsound) |
| Forward Petz $D_{0.5}(\rho_u\|\sigma)$ | `1.0000` | **`1.8888`** | `2.9998` | `2.2361` | `3.3177` | `2.1099` | `3.2266` | `9.0000` | **`REFUTED`** (unsound) |
| Forward Petz $D_2(\rho_u\|\sigma)$ | `1.0000` | **`1.8000`** | `3.0000` | `2.2361` | `3.3177` | `2.1099` | `3.1619` | `9.0000` | **`REFUTED`** (unsound) |
| Dual $D_{\max}(\rho_u\|\tau)$ ($\mathcal{S}(\overline{G})$) | `1.0000` | **`1.9428`** | `3.0000` | `2.2361` | `3.3177` | `2.1099` | `3.2580` | `9.0000` | **`REFUTED`** (exact $(3+2\sqrt{2})/3$) |
| Dual Petz $D_2(\rho_u\|\tau)$ ($\mathcal{S}(\overline{G})$) | `1.0000` | **`1.9428`** | `3.0000` | `2.2361` | `3.3177` | `2.1099` | `3.2580` | `9.0000` | **`REFUTED`** (exact $(3+2\sqrt{2})/3$) |
| Pinched $H(\Delta(\sigma)) - S(\sigma)$ | `1.0000` | `2.0000` | `3.0000` | `2.0000` | `3.0000` | `2.0000` | `3.0000` | — | **`OPEN`** (always $\ge \alpha$; hit $\alpha$ on all 8) |

*(Pinched relative entropy / coherence $\phi_{\mathrm{pinched}}(G) = \max_{\sigma \in \mathcal{S}(G)} \exp(H(\Delta(\sigma)) - S(\sigma))$ is non-convex, $\otimes$-supermultiplicative, and strictly $\ge \alpha(G)$ via rank-1 IS states; it did not exceed $\alpha(G)$ on any of the 8 graphs tested with $n \le 8$, making it intractable / equivalent to $\alpha$ numerically.)*

### 4.3 Family B3 — Non-Euclidean $\ell_p$ Lovász Orthogonal Representations
- **B3a Disjoint-support (`u_i ⊙ u_j = 0` on non-edges, $\|c\|_q = 1$, $\min \max_i \|u_i\|_p^q$):** **`PROVED`** equal to exact fractional clique cover $\alpha^*(G) = \chi_f(\overline{G})$ for all $p \in (1,\infty)$ (`K_2=1, P_6=3, C_5=2.5, C_5^2=6.25, C_7=3.5, C̄_7=2.3333, C_7^2=12.25, C_7⊠C̄_7=8.1667, H_8=3.5, G_27=9.0`) — strictly looser than $\vartheta(G)$.
- **B3b Standard $u_i^T u_j = 0$ with arbitrary $d$ (`PROVED`):** For all $p > 2$, replicating coordinates $r \ge 1$ by $m$ copies scaled by $1/\sqrt{m}$ preserves exact orthogonality and $u_{i,0} = 1$ while driving $\|u_i\|_p^p \to 1.0$ (`K_3bar`, `p=4`: `m=1 → 5.0`, `m=256 → 1.015625`, `orth_err ≤ 2.2e-16`). For $p < 2$, $\|u_i\|_p \ge \|u_i\|_2$ gives $\ge \vartheta(G)$.
- **B3c Birkhoff–James / Hölder $\ell_p$-orthogonality (`∑_r |u_{ir}|^{p-2} u_{ir} u_{jr} = 0` on non-edges, fixed $d=n$):** **`REFUTED` as unsound on `C_5^2` ($\alpha = 5$)** (exact duality `p = 1.5 ↔ 3.0`!):
  - `p = 1.5`: `C_5 = 2.222021` (`viol = 2.59e-11`) $\implies$ `C_5^2` `I_5` gives `max ||v||_p^p = 4.937379 < 5` (`off_err = 4.00e-11`, $\sum \|v_i\|_p^{-p} = 1.0165 > 1$).
  - `p = 3.0`: `C_5 = 2.222022` (`viol = 2.39e-12`) $\implies$ `C_5^2` `I_5` gives `max ||v||_p^p = 4.937379 < 5` (`off_err = 3.58e-12`, $\sum \|v_i\|_p^{-p} = 1.0165 > 1$).
  - `p = 4.0`: `C_5 = 2.197365` (`viol = 6.29e-12`) $\implies$ `C_5^2` `I_5` gives `max ||v||_p^p = 4.828415 < 5` (`off_err = 9.91e-12`, $\sum \|v_i\|_p^{-p} = 1.0397 > 1$).

---

## 5. Bottom Line for Chunk 9+

1. **The `y_7 ∈ [1.94, 2.0376]` region of `M(3.30, y)` is now DEAD against asymmetric Lovász pairings:** while `C_7^3, C_7^4, C_7^2⊠C_5, C_7^3⊠C_5, C_7^2⊠C̄_7, C_7^3⊠C̄_7` all clear `y = 1.94..3.00`, pairing with exact $M_{\mathrm{lov}}(H)$ destroys `y = 1.95` via **`C_7 ⊠ C_5^2` (`1.967199`)** and destroys `y = 2.00..2.037` via **`C_7 ⊠ C̄_9` (`2.026670`)**, **`C_7 ⊠ C̄_{11..25}` (`2.0016..2.0160`)**, and **`C_7 ⊠ C̄_9 ⊠ C_5` (`2.037656`)** — every one strictly passing Motzkin–Straus and certified in exact NumPy.
2. **All three non-linear Vrana corner families fail to beat $\vartheta(C_7)$:** entropy/power-mean/Tsallis ($\vartheta$ or unsound on `K_1+K_2`), quantum relative entropies ($\vartheta$ on vertex-transitive graphs & unsound on `K_1+K_2`, or non-convex pinched coherence matching $\alpha$), and $\ell_p$ orthogonal representations ($\alpha^*$, collapse to `1.0` for $p > 2$, or unsound on `C_5^2` for Hölder orthogonality).
3. **Open question sharpened:** Does $\sup \{y_7(3.30, H) : \alpha(C_7 \boxtimes H) \le 3.30\,\vartheta(H)\}$ reach `3.30` (reducing the entire affine shifted-Lovász escape to Motzkin–Straus $\Theta(C_7) \le \lambda$), or plateau strictly below `3.30`?

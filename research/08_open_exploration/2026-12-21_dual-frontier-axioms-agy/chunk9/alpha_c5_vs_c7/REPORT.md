# Team `Alpha-Beyond-Local-And-Q` — Chunk 9 Report: `C_5`-vs-`C_7` Symmetry-Breaking Diagnostic (`d = 1..4`)

**Directory:** `research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk9/alpha_c5_vs_c7/`  
**Deliverables:**
- [`script.py`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk9/alpha_c5_vs_c7/script.py) — clean, self-contained, `-B -W error` zero-warning execution (`768.52 s`, exit `0`, zero `__pycache__`)
- [`results.json`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk9/alpha_c5_vs_c7/results.json) — strict RFC 8259 JSON (`allow_nan=False`, `87.5 KB`)
- `REPORT.md`

---

## Executive Summary: Where $C_7^{\boxtimes d}$ Truly Breaks Symmetry from $C_5^{\boxtimes d}$

Unlike Chunk 8's $G_{N[0]}$ tensor-embedding theorem (completely symmetric between $C_5$ and $C_7$) and Chunk 5's global 2-point Fourier norms (satisfied by `s_d` for all $d$), **five sharp mathematical asymmetries** separate $C_7^{\boxtimes d}$ from $C_5^{\boxtimes d}$ across `d = 1..4`:

| # | Invariant | $C_5^{\boxtimes d}$ | $C_7^{\boxtimes d}$ | Status |
|---|---|---|---|---|
| **1** | **Exact $\ker(M_d)$ dimension deficit** ($|\{0\}\cup(V\setminus N[0])| - \dim\ker(M_d) = (n-2)^d - 3^d$) | **`0` identically for all $d \ge 1$** (`3=3, 17=17, 99=99, 545=545`) | **`5^d - 3^d` exponential deficit** (`2, 16, 98, 544` for `d=1..4`) | **`PROVED`** |
| **2** | **Schrijver gap $\vartheta - \vartheta'$ on $C_n^{\boxtimes d}\setminus N[0]$** (and $N_+$ vs $N_+'$) | **`0.0000` for all $d = 1..4$** (`diff <= 3e-7`) | **`0.0000` ($d=1$), `0.1144` ($d=2$), `0.1255` ($d=3$)** | **`EXACT_NUMERICAL`** |
| **3** | **1-step conditional gap $\vartheta(C_n^{\boxtimes d}\setminus N[0]) - (\vartheta^d - 1)$** & $\vartheta_{N_+}$ | **`0` for all $d \ge 2$** (`d=1: -0.2361`; `d=2,3,4: 0.0000`) | **`-0.3177` ($d=1$), `-0.2592` ($d=2$), `-0.0438` ($d=3$), `~0` ($d=4$)** | **`EXACT_NUMERICAL`** |
| **4** | **Shifted-clique RLT feasibility on $\mathcal{F}_{\mathrm{lov}}'^{\mathrm{circ}, B_d}$** | **Feasible for all $d \ge 2$** (`min_viol = 0` at `d=2,3,4`) | **Infeasible for $d = 1, 2, 3$** (`+0.1588, +0.0775, +0.0078`); feasible at $d \ge 4$ | **`EXACT_NUMERICAL`** |
| **5** | **Diameter / `|N[0] ∩ N[u]| = 0` & $C_5$-freeness** | `frac_zero = 0` identically; `C_5^2` has 6 induced $C_5$ types | `frac_zero = 0.655 -> 0.738 -> 0.813` (`d=3..5`); `C_7^{1,2}` are **`C_5`-free**, `C_7^3` has induced $C_5$ | **`PROVED` / `EXACT_NUMERICAL`** |

**Crucial caveat (`OPEN` / `REFUTED` as standalone all-$d$ $\Theta(C_7)$ cap):** Every finite-$d$ **local** gap measured here **closes toward $\vartheta^d$ by $d = 4$** on $C_7^{\boxtimes d}$: $\gamma_1(7, d)$ climbs `0.904250 -> 0.976448 -> 0.998800 -> 1.000000` (within `~1e-5` solver accuracy at $d=4$), $\gamma_2(7, d)$ climbs `0.951777 (d=2) -> 0.991872 (d=3)`, and shifted-clique RLT turns feasible at $d = 4$ (`(2\alpha_1)^d \to 0`). Thus **1-step conditioning / $N_+$ alone does NOT persist below $\vartheta^d$ at $d = 4$**. The surviving **all-$d$ structural asymmetry** is the exponential $\ker(M_d)$ deficit $(5^d - 3^d)$ (the forbidden $b=0,\xi\neq 0$ shell has dimension $5^d - 1 \gg 3^d - 1 = |N(0)|$) and the non-vanishing Schrijver gap $\vartheta - \vartheta'$ on $C_7^d \setminus N[0]$ (`d=2, 3`, `d=4` `OPEN` due to `9,010` non-edge orbits).

---

## 1. Exact Conditional-Graph Gap $\vartheta(C_n^{\boxtimes d}\setminus N[0])$ & $\vartheta'$ (`d = 1..4`)

### 1.1 Exact Orbit Verification & $B_d$ Block-Diagonalization
For $H_{n,d} = C_n^{\boxtimes d} \setminus N[0]$, $|V| = n^d - 3^d$. Full $C_7^d$ nonzero $B_d$-orbits from `0` (verified directly):
- `d = 1`: `total = 3` (`edge = 1`, `nonedge = 2`)
- `d = 2`: `total = 9` (`edge = 2`, `nonedge = 7`)
- `d = 3`: `total = 19` (`edge = 3`, `nonedge = 16`)
- `d = 4`: `total = 34` (`edge = 4`, `nonedge = 30`)

Using Mackey little-group decomposition ($S_a \times S_b$ on canonical sign-pattern sector $W_{a,b}$) and self-adjoint rank-1 minimal Young idempotents $e_\lambda \otimes e_\mu$, `End_{B_d}(R^{V})` splits into `2, 5, 9, 16` blocks for $C_5^{1..4}$ (max block `1, 4, 9, 16`) and `2, 5, 10, 19` blocks for $C_7^{1..4}$ (max block `2, 10, 27, 58`), verified exact by hook-content completeness (`sum d_ir * mult == |V|`).

### 1.2 Universal 1-Step Ceiling & `N_+` Equivalence (`PROVED` + `EXACT_NUMERICAL`)
**Theorem (`PROVED`):** For every graph $G$ and vertex $0 \in V(G)$, $1 + \vartheta(G \setminus N[0]) \le \vartheta(G)$, with equality iff there exists $X \in \mathcal{F}_{\mathrm{lov}}(G)$ supported on $\{0\} \cup (V \setminus N[0])$ with $X_{00} = 1/\vartheta(G)$.  
*Proof:* Given optimal $X_H$ for $\vartheta(H)$ ($H = G \setminus N[0]$), set $w = X_H \mathbf{1}$ ($\mathbf{1}^T w = \vartheta(H)$). By Cauchy–Schwarz, $\vartheta(H) X_H - w w^T \succeq 0$, so $\tilde X = \frac{1}{1+\vartheta(H)}\begin{pmatrix} 1 & w^T \\ w & \vartheta(H) X_H \end{pmatrix}$ (zero on $N(0)$) is a valid primal $\vartheta(G)$ matrix with $\langle J, \tilde X \rangle = 1 + \vartheta(H)$. Conversely, any $X \in \mathcal{F}_{\mathrm{lov}}(G)$ vanishing on $N(0)$ with $X_{00} = t$ satisfies $\vartheta(G) \le (\sqrt{t} + \sqrt{(1-t)\vartheta(H)})^2 \le 1 + \vartheta(H)$, tight uniquely at $t = 1/\vartheta(G)$. $\square$

| Graph | $|V|$ | `nE_orb` | `vars` | $\vartheta(H)$ | $\vartheta^d - 1$ | Gap $\vartheta(H) - (\vartheta^d-1)$ | $\gamma_1$ | $\vartheta'(H)$ | $\vartheta - \vartheta'$ | $\gamma_1'$ | $\vartheta_{N_+}$ | $\vartheta_{N_+}'$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $C_5^1\setminus N[0]$ | 2 | 1 | 2 | `1.00000000` | `1.23606798` | `-0.236068` | `0.89442719` | `1.00000000` | `0.0000` | `0.89442719` | `2.00000000` | `2.00000000` |
| $C_5^2\setminus N[0]$ | 16 | 9 | 23 | **`4.00000000`** | `4.00000000` | **`0.000000`** | **`1.00000000`** | `4.00000000` | `0.0000` | `1.00000000` | `5.00000000` | `5.00000000` |
| $C_5^3\setminus N[0]$ | 98 | 40 | 146 | **`10.18033992`** | `10.18033989` | **`0.000000`** | **`1.00000000`** | `10.18033990` | `0.0000` | `1.00000000` | `11.18033992` | `11.18033989` |
| $C_5^4\setminus N[0]$ | 544 | 127 | 674 | **`24.00000033`** | `24.00000000` | **`0.000000`** | **`1.00000001`** | `24.00000004` | `0.0000` | `1.00000000` | `25.00000003` | `25.00000001` |
| $C_7^1\setminus N[0]$ | 4 | 2 | 6 | **`2.00000000`** | `2.31766721` | `-0.317667` | `0.90424983` | `2.00000000` | `0.0000` | `0.90424983` | `3.00000000` | `3.00000000` |
| $C_7^2\setminus N[0]$ | 40 | 23 | 119 | **`9.74768239`** | `10.00691570` | **`-0.259233`** | `0.97644814` | **`9.63327086`** | **`0.1144`** | `0.96605363` | `10.74768238` | `10.63327084` |
| $C_7^3\setminus N[0]$ | 316 | 124 | 1,261 | **`35.47345313`** | `35.51728327` | **`-0.043830`** | `0.99879974` | **`35.34797726`** | **`0.1255`** | `0.99536367` | `36.47345310` | `36.34797692` |
| $C_7^4\setminus N[0]$ | 2,320 | 474 | 9,514 | **`120.15220119`** | `120.15219321` | **`+0.000008`** | **`1.00000007`** | *(9,010 nNE)* | `OPEN` | `OPEN` | `OPEN` | `OPEN` |

- **Raw full-graph SDP cross-checks (all `[Solved]`):** `C_5^1`: `diff_th = 5.66e-10, diff_th' = 1.11e-16`; `C_5^2`: `3.71e-9, 3.48e-9`; `C_5^3`: `2.95e-8`; `C_7^1`: `1.30e-10, 2.26e-11`; `C_7^2`: `1.99e-9, 1.68e-9`.
- **$C_7^4 \setminus N[0]$ solver diagnostics:** `status = Solved`, `eq_res = 5.66e-11`, `dual_res = 2.97e-7`, `min_primal_eig = -4.46e-11`, `min_dual_eig = 1.41e-7`. With `~185,000` edges, `185,000 * 5.66e-11 = 1.05e-5` (and `58 * 2.97e-7 = 1.72e-5`), explaining the `+7.98e-6` rounding above the theoretical ceiling $\vartheta^4 - 1 = 120.15219321$.
- **Exact `N_+` identity (`EXACT_NUMERICAL`):** Across **all** 7 computed cases ($C_5^{1..4}$, $C_7^{1..3}$), $\vartheta_{N_+}(C_n^{\boxtimes d}) = 1 + \vartheta(C_n^{\boxtimes d} \setminus N[0])$ and $\vartheta_{N_+}'(C_n^{\boxtimes d}) = 1 + \vartheta'(C_n^{\boxtimes d} \setminus N[0])$ to `<= 3e-7`.
- **Consequence:** Because $\vartheta(C_7^d \setminus N[0]) < \vartheta^d - 1$ for $d = 1, 2, 3$, **no** matrix anywhere on $\mathcal{F}_{\mathrm{lov}}(C_7^d)$ lifts to a 1-step `N_+` / `L(x_0)` localizer at $d = 1, 2, 3$; at $d = 4$, the pure Lovász gap closes to `~0`. Whether $\vartheta'(C_7^4 \setminus N[0]) < \vartheta^4 - 1$ remains **`OPEN`** (`9,010` non-edge orbits).

### 1.3 2-Step Conditioning $\vartheta(C_n^{\boxtimes d} \setminus (N[0] \cup N[u]))$

- **`C_5^2`** (`v^2 - 2 = 3.000000`, `alpha = 5`): `(0,2): th=2.236068 (g2=0.847214)`, **`(1,2): th=3.000000 (g2=1.000000)`**, `(2,2): th=2.000000 (g2=0.800000)` (all `sch = 0`). Uniquely forces every 5-IS in $C_5^2$ to use distance type `(1,2)`.
- **`C_5^3`** (`v^3 - 2 = 9.180340`, `alpha = 10`): all 6 orbits strictly `< 1` (`(0,0,2): 8.944272`, `(0,1,2): 9.031086`, `(0,2,2): 8.717493`, **`(1,1,2): 9.040294 (g2=0.987474)`**, `(1,2,2): 8.906270`, `(2,2,2): 8.955994`).
- **`C_7^2`** (`v^2 - 2 = 9.006916`, `alpha = 10`): all 7 orbits strictly `< 1` with **large Schrijver gaps** — `(0,2): 8.367918/8.316653 (sch=0.0513)`, `(0,3): 8.060496/8.059323 (0.0012)`, **`(1,2): 8.476126/8.398190 (0.0779, g2=0.951777)`**, **`(1,3): 8.455799/8.406051 (0.0497, g2'=0.945410)`**, `(2,2): 8.000000/8.000000 (0)`, `(2,3): 8.092067/8.072903 (0.0192)`, `(3,3): 8.000000/8.000000 (0)`. Note `2 + max_u th' = 10.4061 < 11` directly proves $\alpha(C_7^2) = 10$!
- **`C_7^3`** (`v^3 - 2 = 34.517283`, 4 symmetric orbits via exact $Z_2^3$ / $S_3 \times Z_2$ block reduction): `(0,0,2): 34.153991 (g2=0.990051)`, `(0,0,3): 33.783945 (0.979918)`, **`(2,2,2): 34.220463 (0.991872)`**, `(3,3,3): 34.218970 (0.991831)`.

---

## 2. Exact Lovász Optimal-Face Dimension & `CP`-Distance Asymmetry

### 2.1 Exact $\ker(M_d)$ Deficit Theorem (`PROVED`)
For odd $n \ge 5$ with $m_f = (n-1)/2$, let $B_1 = \vartheta_1 I + \frac{\vartheta_1}{2\cos(\pi/n)} A_{C_n}$. Its Fourier eigenvalues are $n$ ($k=0$), $0$ ($k = \pm m_f$), and strictly positive elsewhere. Hence the optimal Lovász dual $M_d = B_1^{\otimes d} - J \succeq 0$ has exact kernel
$$\ker(M_d) = \operatorname{span}\big\{\chi_\xi : \xi = 0 \text{ or } \exists j,\ \xi_j \in \{\pm m_f\}\big\}, \qquad \dim \ker(M_d) = 1 + n^d - (n - 2)^d.$$
Every $X \in \mathcal{F}_{\mathrm{lov}}(C_n^{\boxtimes d})$ satisfies $\operatorname{range}(X) \subseteq \ker(M_d)$ (forcing $b_0 = 0$ for $\xi \neq 0$). Comparing to $|\{0\} \cup (V \setminus N[0])| = 1 + n^d - 3^d$:
- **$C_5^{\boxtimes d}$:** $(n-2)^d = 3^d \implies$ **deficit $= 0$ for all $d \ge 1$** (`3=3, 17=17, 99=99, 545=545`).
- **$C_7^{\boxtimes d}$:** $(n-2)^d = 5^d > 3^d \implies$ **exponential deficit $= 5^d - 3^d$** (`2, 16, 98, 544` for `d = 1..4`).

### 2.2 Optimal-Face Dimensions, Redundancy & Extreme Points
- **Full non-symmetric $\mathcal{F}_{\mathrm{lov}}$ and $\mathcal{F}_{\mathrm{lov}}'$ (QR row-dedup):**
  - `C_5^1`: `ker=3, eq_rk=6 (redund=0), lin_aff_dim=0, center_rk=3/3, dnn_rk=3/3`
  - `C_7^1`: `ker=3, eq_rk=6 (redund=2), lin_aff_dim=0, center_rk=3/3, dnn_rk=3/3`
  - `C_5^2`: `ker=17, eq_rk=101 (redund=0), lin_aff_dim=52, center_rk=17/17, dnn_rk=17/17`
  - `C_7^2`: `ker=25, eq_rk=193 (redund=4), lin_aff_dim=132, center_rk=25/25, dnn_rk=25/25` *(4 linearly dependent edge constraints on $C_7^2$ vs 0 on $C_5^2$!)*
- **Circulant non-$B_d$ $\mathcal{F}_{\mathrm{lov}}^{\mathrm{circ}}$:** Exact formula $\dim_{\mathrm{aff}} = \frac{n^d - (n-2)^d - (3^d - 1)}{2}$ verified for `C_5^{1..4}` (`0, 4, 36, 232`) and `C_7^{1..3}` (`0, 8, 96`).
- **Circulant $B_d$-invariant $\mathcal{F}_{\mathrm{lov}}^{\mathrm{circ}, B_d}$:**

| Graph | `nz_ker` | `aff_dim` | `DNN` | `clq_RLT` | `min_viol(clq_RLT)` | `max_clq(s_d)` | `min max_{ξ≠0} p_hat` |
|---|---:|---:|---|---|---:|---:|---:|
| $C_5^1$ | 1 | 0 | `True` | `False` | `+0.23607` | `1.23607` | `1.38197` |
| $C_5^2$ | 3 | 1 | `True` | **`True`** | **`0.00000`** | `1.10557` | `1.38197` |
| $C_5^3$ | 6 | 3 | `True` | **`True`** | **`0.00000`** | `0.98885` | `1.38197` |
| $C_5^4$ | 10 | 6 | `True` | **`True`** | **`0.00000`** | `0.88446` | `1.38197` |
| $C_7^1$ | 1 | 0 | `True` | `False` | `+0.15883` | `1.15883` | `1.84117` |
| $C_7^2$ | 4 | 2 | `True` | **`False`** | **`+0.07750`** | `1.09846` | `1.84117` |
| $C_7^3$ | 10 | 7 | `True` | **`False`** | **`+0.00777`** | `1.04124` | `1.84117` |
| $C_7^4$ | 20 | 16 | `True` | **`True`** | **`0.00000`** | `0.98700` | `1.84117` |

  - **`C_5^2` extreme points (line segment, `dim=1`):** `p_I = [0, 0.5, 0]` (`phat = [0, 2.5, 0]`, exact average of optimal $M=5$ IS $I_5$) and `s_1^{\otimes 2}` (`p = [0.61803, 0, 0.38197]`). Both `s_d` and `s_1^d` sit in $\mathcal{F}_{\mathrm{lov}}^{\mathrm{circ}, B_d}$ (`err <= 4.3e-13`).
  - **Shifted-clique RLT exact scaling on `s_d` (`PROVED`):** $\max_{K\not\ni 0} \sum_{v \in K} s_d(v) = (2\alpha_1)^d (1 - h_{\min}/2)$, where $h_{\min} = \min_u(g_1(u)+g_1(u+1))$ (`-0.763932` on $C_5$, `-0.445042` on $C_7$). Because $2\alpha_1 < 1$ on both (`0.894427` on $C_5$, `0.947905` on $C_7$), this drops below `1` at $d=3$ on $C_5$ and $d=4$ on $C_7$.

### 2.3 Exact `CP_N`, Parrilo $\mathcal{K}_n^{(1)}$, and Induced-$C_5/C_7$ Horn Tests
- **Exact `CP_N` distance `0` (`PROVED`):** `C_5^2` opt ($M=5$), `C_5^4` product ($M=25$), and `C_5^4` nonlinear keyed-flat ($M=25$) all give rank-1 nonnegative $X = \frac{1}{M}\mathbf{1}_I \mathbf{1}_I^T \in \mathcal{CP}_N \cap \mathcal{F}_{\mathrm{lov}}(C_5^d)$ (`b_0` mass `<= 3.6e-31`, `max_phat_nz = M`).
- **Parrilo $\mathcal{K}_n^{(1)}$ (`EXACT_NUMERICAL`):** $\vartheta^{(1)}(C_5) = 2.00000001 = \alpha(C_5)$, $\vartheta^{(1)}(C_7) = 3.00000004 = \alpha(C_7)$, $\vartheta^{(1)}(\overline{C_7}) = 2.00000004 = \alpha(\overline{C_7})$.
- **Induced $C_5/C_7$ Horn copositive tests on $\mathcal{F}_{\mathrm{lov}}'^{\mathrm{circ}, B_d}$:**
  - `C_5^1`: 1 induced $C_5$, `min_viol = +0.590170` (infeasible).
  - `C_7^1`: 0 induced $C_5$'s; 1 induced $C_7$, `min_viol = +1.111835` (infeasible).
  - `C_5^2`: 6 induced $C_5$ types (`s_d`: `-1.118034` pass, `s_1^2`: `+0.590170` fail); 6 induced $C_7$ types (both pass).
  - `C_7^2`: **strictly $C_5$-free** (`0` induced $C_5$ types!).
  - **`C_7^3`:** contains an explicit verified induced $C_5$: `[(0,0,0), (1,1,0), (0,2,6), (6,1,5), (6,0,6)]`, with non-edge diffs `2*(0,1,2) + 2*(1,1,2) + (0,2,2)`. Its Horn sum on `s_3` is `0.776039 <= 2.5` (passes trivially because `s_3(u) <= 0.141747` on non-edges).

---

## 3. Exact Körner Graph Entropy, Simonyi Splitting Defect & `|N[0] ∩ N[u]|` Spectrum

### 3.1 Exact Körner Entropy (`CLARABEL` `ExpCone` + `PSDTriangleCone`)
For vertex-transitive $G$ at uniform $p$, $H_{\mathrm{VP}}(G, \mathrm{unif}) = \log_2(|V|/\alpha(G))$ (verified via `CLARABEL` `ExpCone` over the exact Bron–Kerbosch MIS polytope on `C_5, C_7, C_7c` to `<= 6.4e-10`) and $H_{\mathrm{TH}}(G, \mathrm{unif}) = \log_2(|V|/\vartheta(G))$ (all `H_TH' == H_TH`).

| Graph | $|V|$ | $\alpha$ | $\omega$ | $\vartheta$ | $H_{\mathrm{VP}}$ | $H_{\mathrm{TH}}$ | `def_VP` | `def_TH` | Simonyi $\log_2(\vartheta/\alpha)$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $C_5$ | 5 | 2 | 2 | `2.236068` | `1.321928` | `1.160964` | `0.321928` | `-7.07e-10` | `0.160964` |
| $C_7$ | 7 | 3 | 2 | `3.317667` | `1.222392` | `1.077186` | `0.222392` | `-2.14e-11` | `0.145207` |
| $\overline{C_7}$ | 7 | 2 | 3 | `2.109916` | `1.807355` | `1.730169` | `0.222392` | `-2.14e-11` | `0.077186` |
| $C_5^2$ | 25 | 5 | 4 | `5.000000` | `2.321928` | `2.321928` | `0.321928` | `-3.38e-09` | **`0.000000`** |
| $C_7^2$ | 49 | 10 | 4 | `11.006916` | `2.292782` | `2.154371` | `0.292782` | `+8.95e-09` | **`0.138410`** |
| $C_7 \boxtimes \overline{C_7}$ | 49 | 7 | 2 | `7.000000` | `2.807355` | `2.807355` | `1.807355` | `+3.89e-08` | **`0.000000`** |

- **`TH` splitting defect `def_TH = H_TH(G) + H_TH(Gbar) - H(unif)` is `0` identically** on all 6 vertex-transitive graphs (since $\vartheta(G)\vartheta(\overline{G}) = |V|$).
- On `C_5, C_7, C_7c`, uniform `p` maximizes the sampled `VP` splitting defect across 30 Dirichlet draws (`0.321928` on `C_5`, `0.222392` on `C_7, C_7c`), and at a max-IS distribution `H_G = 0`, `H(p) - H_G = log2(alpha)` exactly (`err <= 5e-10`).

### 3.2 Exact Neighborhood-Intersection Spectrum `|N[0] ∩ N[u]|` (Real Seeds vs. `s_d` / `q_3`)
Because `q_3` rescales off-diagonal `p(u)` uniformly by `c^{-1}`, its **normalized** pair distribution is identical to `s_d(\vartheta)`:

| Witness | $q$ | $d$ | $M$ | Real `mean` | `s_d`/`q_3` `mean` | Mean Ratio | Var Ratio | Real `frac_zero` | `s_d`/`q_3` `frac_zero` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `C_5^2 opt` | 5 | 2 | 5 | `2.00000` | `2.10557` | `0.9499` | `0.000` | **`0.00000`** | `0.00000` |
| `C_5^4 KF` | 5 | 4 | 25 | `8.40000` | `8.41447` | `0.9983` | `1.032` | **`0.00000`** | `0.00000` |
| `C_7^3 M=33` | 7 | 3 | 33 | `1.57197` | `1.65428` | `0.9502` | `0.913` | **`0.65530`** | `0.63796` |
| `C_7^4 M=108` | 7 | 4 | 108 | `2.32606` | `2.33762` | `0.9951` | `0.982` | **`0.73832`** | `0.74039` |
| `C_7^5 M=367` | 7 | 5 | 367 | `3.18788` | `3.18892` | `0.9997` | `0.978` | **`0.81320`** | `0.81426` |

- **Sharpest structural difference:** `frac(|N[0] ∩ N[u]| = 0) == 0` identically on $C_5^{\boxtimes d}$ (diameter 2), whereas on $C_7^{\boxtimes d}$ it grows rapidly (`0.655 -> 0.738 -> 0.813 -> 1`, tracking pairs with at least one distance-3 coordinate).
- **Diagnostic warning:** Both the mean and variance of `|N[0] ∩ N[u]|` on high-density $C_7$ seeds match `s_d` / `q_3` to `<= 2.2%` at `d = 4, 5` (`mean_ratio = 0.9997` at `d = 5`), so low-order moments of `|N[0] ∩ N[u]|` do **not** separate real codes from `s_d`.

---

## Key Open Target Left for Chunk 10

The **only** two concrete $C_7$-specific asymmetries identified here that do **not** already collapse to `0` by $d = 4$ are:
1. **Exponential $\ker(M_d)$ deficit ($5^d - 3^d$ vs `0` on $C_5$):** On $C_7^{\boxtimes d}$, any primal matrix achieving $\vartheta^d$ is orthogonal to a $(5^d - 1)$-dimensional forbidden subspace ($b_0 = 0, \xi \neq 0$), vastly larger than $|N(0)| = 3^d - 1$.
2. **Schrijver gap $\vartheta - \vartheta'$ on $C_7^{\boxtimes d} \setminus N[0]$ (`0.1144` at $d=2$, `0.1255` at $d=3$, vs `0` for all $C_5^{1..4}$):** Computing $\vartheta'(C_7^4 \setminus N[0])$ (or bounding $\vartheta'(C_7^d \setminus N[0]) - (\vartheta^d - 1)$ directly via a structured dual $Z \ge 0$ certificate) tests whether Schrijver nonnegativity keeps a persistent gap even after pure Lovász $\vartheta(C_7^4 \setminus N[0])$ closes to `~0`.

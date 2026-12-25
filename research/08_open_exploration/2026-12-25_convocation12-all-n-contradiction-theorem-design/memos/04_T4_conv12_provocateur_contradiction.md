# Convocation 12 — Chair T4 Memo (Cross-Domain Provocateur): Two Fresh All-$n$ Proof-by-Contradiction Mechanisms (`Post-Move 49`)

_Date: 2026-12-25 · Chair: **T4 — Cross-Domain Provocateur** · Anchor: `origin/main` `486daa4d8` (post-Move 49)_  
_Scope: Design & adversarial stress-test ONLY. Only this file was written; `ShannonC7/`, `papers/`, `RESULTS.md`, `docs/OBSTRUCTION_MATRIX.json`, and all prior campaigns remain untouched._  
_Corridor (unchanged): `3.258840066218353` (Lean 4) `<= 3.2588407547461085` (`d=700` C23) `<= Theta(C_7) <= vartheta(C_7) = 3.3176672073940954` (`u_1 = 0.554958132`, log-gap `0.0178903522`)._

---

## 0. Executive Verdict & Prior-Art Query Receipts (`Rule 2`)

Every standard conic, positive-map, submodular-rank, low-fugacity cluster, total-degree polynomial, bare hypercontractive, and $s = u_1$ $\eta > 0 / \beta > 0$ proxy is **closed** (`B1–B51`, `ConicSubmultCollapse.lean`, `S29-A1.5`, `T4-KILL-1`, `47B`, `49B`). Below I propose **two genuinely distinct, non-SDP, non-Lasserre, non-Lovász, non-$U^3$ all-$n$ proof-by-contradiction mechanisms** — both explicitly anchored to exact proved starting theorems (zero handwaving, zero reskinned `T4-KILL-1` proxies) — **plus** an exact 3-line algebraic kill of naive Route II (`W_B0_frac -> 0` is **FALSE** as a spectral consequence of $\Theta(C_7) = \vartheta(C_7)$!) and a brutally honest Q3 self-attack.

1. **`M-T4-1` — Anisotropic Multi-Affine Log-Concavity Staircase on $[u_1, 1]^n$** *(multi-variate polynomial concavity / thermodynamic integration — **completely eliminates the unproved `C_1 >= 0` & `G2` hypotheses** of Route I via a 4-line unconditional kink-safe theorem, reducing $\Theta(C_7) < \vartheta(C_7)$ to a proportional-cut edge-activity floor $\frac{1}{n}\sum_{k=\lceil\theta_0 n\rceil}^n \bar{\mu}_{n, k}(s_0) \ge c > 0$ at $s_0 \in (u_1, 1]$!)*
2. **`M-T4-2` — Dual-Scale $W_{1/2}$/$W_{u_1}$ Unit-Cube-Tile Packing Paradox & $w_2$-Filtered Real-Space Shift Coupling** *(statistical mechanics of disjoint unit-cube tilings $S_n = \mathbf{1}_{I_n} * \mathbf{1}_{\{0,1\}^n} \in \{0,1\}^{\mathbb{Z}_7^n}$ — explains why `W_B0_frac` decays exponentially on **every** $C_5^{\boxtimes n}$ code ($\rho_5/2 = 0.947214 < 1$), sits identically at criticality on $C_6$ ($\rho_6/2 \equiv 1$), and **blows up at $k = \pm 2$** on $C_7$ ($\rho_7/2 = 1.032481 > 1$), redirecting Route II to the $w_2$-heavy tail coupled to exact Boolean shift correlations $c_2(S_n), c_3(S_n)$ and `M47C`'s $Y_1$ $\pm 3$ modes!)*

### Exact Query Receipts (`CUDA_VISIBLE_DEVICES=""`, 1-thread `-B -W error`)

| Tool | Exact Query String | Key Hits / Diagnostic Outcome |
|---|---|---|
| `atlas_query.py --open-seams` | open seams | `S1..S6` retrieved (`S1` updated with `T4-KILL-1` & equicontinuity gap) |
| `atlas_query.py --search` | `"hard-core cavity Bethe Kikuchi replica spin-glass Pirogov-Sinai cluster expansion"` | `0` (multi-token AND) |
| `atlas_query.py --search` | `"slice rank polynomial Croot-Lev-Pach Tao Nullstellensatz submodular"` | `0` (multi-token AND) |
| `atlas_query.py --search` | `"reverse hypercontractivity Brascamp-Lieb SDPI Marton log-Sobolev Talagrand transport"` | `0` (multi-token AND) |
| `atlas_query.py --search` | `"slice"`, `"Gibbs"`, `"SDPI"`, `"hypercontractivity"`, `"entropy"` | Buckets `02, 08, 11, 30, 42, 45` + Seams `S1, S6` |
| `atlas_query.py --bucket` | `11, 16, 28, 34, 40, 45, 46, 49` | Exact closures verified (`B11` `D=10`, `B16` `H_f=7/2`, `B28` Lee–Yang, `B34` KP/Dob/PS/Bethe/Kikuchi, `B40` `p2_w12`, `B45` `R_2/R_J/R_full/SDPI`, `B46` `G_p >= 0.1238`, `B49` exact-$\mathbb{Q}$ $\alpha_q$) |
| `atlas_query.py --search` | `"spectral independence"`, `"analytic rank"`, `"Ollivier"`, `"Kantorovich"`, `"Newton"`, `"occupancy"` | `0` buckets each |
| `archive_search.py` | `"Bethe Kikuchi cavity replica spin glass"` | `stage15`, `stage17`, `stage28/HISTORY_CHECK_ATTACK3.md` (unexplored Guerra/FL/BGT) |
| `archive_search.py` | `"Pirogov-Sinai cluster expansion Mayer Lee-Yang"` | `W1_STAT.md`, `B34` neutral flips `5^d - 3^d` |
| `archive_search.py` | `"slice rank Croot-Lev-Pach polynomial method"` | `cycle25`, `stage29`, `stage36`, `SLICE_RANK_PROBE_2026-12-17.md` |
| `archive_search.py` | `"reverse hypercontractivity Brascamp-Lieb log-Sobolev"` | `stage15`, `c7_discovery_lab`, `operation_c7_crash`, `S31_1_NONCONIC_WRAP_DUALS.md` |
| `archive_search.py` | `"hard-core lattice gas fugacity occupancy correlation decay"` | `stage37 P2_2`, `stage38 D7` (1-ball DJPR `4.6667^n`, TRW `3.5`) |
| `archive_search.py` | `"SDPI Marton optimal transport Talagrand Bobkov"` | `stage29` (`W_2` loses bite vs $L_\infty$), `stage31`, `Bucket 33` |
| `archive_search.py` | `"Guerra Toninelli Franz Leone interpolation"` | `stage28 ATTACK3_EXACT_MECHANISM.md` (`Thm 3A.1` $m<1$ vs $m=1$, `Thm 3A.2` FL $\Delta\ge 0$) |
| `archive_search.py` | `"Parisi Zamponi replicated liquid L_inf cube"` / `"W_B0_frac s_c detachment"` | `stage28 Thm 3A.4`, `stage33 S33_B`, `move49`, `stage33 BEAT1_T33_C` |
| `archive_search.py` | `"spectral independence entropy factorization MLSI Glauber"` / `"Newton polytope weighted monomial slice rank F_7"` / `"DJPR occupancy fraction local neighborhood hard-core"` | `seminar4` (MLSI wrong sign), `stage38 D7-2` (`DJPR (14/3)^d`), `cycle26` |
| `archive_search.py` | `"Ollivier-Ricci Bakry-Emery discrete curvature entropy"` / `"analytic rank bias Gowers F_7 polynomial"` / `"Bregman Sinkhorn matrix scaling permanent"` | `stage27`, `cycle25 P25.2b` (Brégman–Minc), `B34` |
| `archive_search.py` | `"Track M M42-B multi-fiber anisotropic"` / `"multi-affine Lorentzian Branden Huh staircase coordinate"` / `"hypergraph container Balogh Morris Samotij Saxton Thomason"` | `move42` (`M42-B` fixed-$k$ lower-bound seed `(6,5)..(8,5)`), `stage33/34/38` HOC containers |
| `archive_search.py` | `"asymmetric polynomial method weighted slice rank partition rank"` / `"communication complexity rank log-rank fooling set"` / `"Friedgut sharp threshold KKL influence junta"` | `gen14 S43`, `gen21`, `stage15 Wall 28A`, `cycle26 F175/F176/F186` |
| `archive_search.py` | `"Galois conjugate u_2 u_3 L_I norm Liouville S42"` / `"anisotropic staircase coordinate-wise concavity M_{n,k}"` / `"Schrodinger bridge entropic optimal transport C7"` | `Thm S42`/`stage36 T1.4` (Liouville norm killed — **avoided!**), `stage21 Phi_EOT` (`C_{19}^2/C_{25}^2` kill — **avoided!**), `socratic_step23` (pointwise-in-$p$ discrete LC in $k$ fails — **distinct from our continuous slice theorem!**) |
| `archive_search.py` | `"Naslund partition rank sunflower"` / `"Bobkov isoperimetric log-Sobolev discrete"` / `"1-tight swap domination clique neighborhood"` | `CS41-Class1-2x`, `stage28 Thm 3B.1` (`T_1(x)` clique lemma), `docs/notes/RESEARCH_BREAKTHROUGHS.md` |
| `archive_search.py` | `"s > u_1 reverse hypercontractivity Brascamp-Lieb"` / `"Fokker-Planck JKO Wasserstein Otto Villani C7"` / `"Witsenhausen Gacs Korner common information C7"` / `"V_FP Franz-Parisi overlap potential COP(s)"` / `"G_p 0.1238182 partition pinching"` | `stage29` (`White Space 5`), `stage33 S33_B` (`V_FP(alpha-1)=alpha`), `B46` (`G_p` open only on `(0, 0.1238)`) |

### Local Zero-Matmul Sanity Verification Receipt (Pure Stdlib, 1-Thread `-B -W error`, `< 2 s`)

All numbers below were computed directly in pure Python stdlib (zero numpy/scipy/BLAS/matmul, `CUDA_VISIBLE_DEVICES=""`):
- **`M-T4-1` (`C_7^2` anisotropic staircase):** `s_0=0.60`: $\Psi = (11.006916, 10.874307, 10.723048)$, `kkt <= 2.5e-9`, $\mu_1 = 0.14048$, $\mu_2 = 0.14990$ (matches Move 49B `Lambda = 0.1499` to 4 digits!), $d_1 = 0.01212 \ge 0.01060$, $d_2 = 0.01401 \ge 0.01132$; `s_0=0.75`: $\Psi = (11.006916, 10.568882, 10.306122)$, $\mu_1 = 0.10339$, $\mu_2 = 0.05431$, $d_1 = 0.04061 \ge 0.02726$, $d_2 = 0.02518 \ge 0.01423$; `s_0=1.00`: $\Psi = (11.006916, \mathbf{10.317667}, 10.000000)$ (`10.317667 == 7 + vt_7`!), $\mu_1 = 0.04514$, $\mu_2 = 0.00000$, $d_1 = 0.06467 \ge 0.02029$, $d_2 = 0.03127 \ge 0.00000$; **`C_5^2` `s_0=1.00`:** $\Psi = (5.000000, 5.000000, 5.000000)$, $\mu_1 = \mu_2 = 0.00\mathrm{e}{+00}$.
- **`M-T4-2` exact `W_{1/2}/W_{u_1}` ratios $\rho_q(k)/2$:** `C_7 (k=0,1,2): [0.947905, 0.959497, 1.032481]`; `C_5 (k=0,1): [0.894427, 0.947214]`; `C_6 (k=0,1,2): [1.0, 1.0, 1.0]`. Exact `Cbar_7 W_*`: $s_2 = 0.801937736$, $s_3 = 0.356895868$, eigenvalues `(3.317667207, 0, 0, 1.841166396)`.
- **Line-occupancy census (`S_n = I_n + {0,1}^n`):** `C5^2_I5`: `mu_S=0.8, m_cond={2:1.0}, E_sb_m=2.0, kiss_frac=0.5`; `C5^4_KFch_p1`: `mu_S=0.64, m_cond={1:0.1777, 2:0.8223}, E_sb_m=1.9025, kiss_frac=0.45125`; `C5^6_I3ch_p1`: `mu_S=0.512, m_cond={1:0.3124, 2:0.6876}, E_sb_m=1.81492, kiss_frac=0.40746`; `C7^2_I10`: `mu_S=0.81633, m_cond={2:0.1429, 3:0.8571}, gaps={(2,(0,3)):0.1429, (3,(0,0,1)):0.8571}, E_sb_m=2.9, kiss_frac=0.65`.
- **Q3 finite-$n$ `W_B0_frac` deletion check:** `I_5^2 (25v): 2.783e-31` $\to$ `drop u_1=0 (20v): 0.284037`; `KF_chiral (25v): 2.897e-31` $\to$ `drop u_1=0 (20v): 0.284037` (vs. exact upper bound `0.947214^4 * 0.2 / 0.488 = 0.3299`!).

---

## 1. Mechanism 1 (`M-T4-1`): Anisotropic Multi-Affine Log-Concavity Staircase on $[u_1, 1]^n$ *(Zero `C_1`, Zero `G2`!)*

### 1.1 Origin & Exact Prior-Art Break
- **Cross-domain primitive:** Multi-affine polynomial geometry (Brändén–Huh coordinate-wise slice concavity) + anisotropic thermodynamic integration on the $n$-dimensional coupling hypercube $[0, 1]^n$ — **outside** SDP, Lasserre, Lovász, and Gowers-$U^3$.
- **Exact closed buckets / hidden assumptions broken:**
  - **Route I `C_1 >= 0` & `G2` bottleneck:** Isotropic `C_1/SP` (`2026-12-18_c1-sp-stress-test`, Move 49B) required the **unproved** all-$n$ inequality `C_1 >= 0` (`(log m_n(s))'' <= 0`) to convert a point floor at $s_0$ into an interval floor. **`M-T4-1` deletes `C_1 >= 0` and `G2` completely**, replacing them with a 4-line **unconditional** theorem.
  - **`socratic_step23` (`lc_pointwise.py`):** Refuted *discrete* pointwise-in-$p$ log-concavity in $k$ (`157/200` violations at $d=2$). **`M-T4-1` uses *continuous* single-coordinate multi-affine concavity in $t \in [u_1, 1]$ at global minima** — unconditionally valid for all $n, k, G$ even at non-differentiable kinks!
  - **`M42-B` (fixed-$k$ `Track M` kill):** Tested lower-bound seeds $I_{367}\vartheta_7^{d-5}$ at fixed $n - k = 5$, $\beta \in \{1, 100\}$. **`M-T4-1` works on proportional $\theta = k/n \in [\theta_0, 1]$ edge-activity marginals $\bar{\mu}_{n, k}(s_0)$ at $s_0 \in (u_1, 1)$** (avoiding both fixed-$k$ saturation and the $\beta \to \infty$ kink).
  - **`B20–B22, B25–B26, B41–B42, B45` (`u_1`-face relaxations):** Non-conic, global simplex minimum strictly away from the $u_1$-face on $k = \theta n$ coordinates.
  - **`B16, B38, B39, S29-A1.5, ConicSubmultCollapse.lean`:** Non-conic, non-rank, non-positive-map, non-PSD-hierarchy functional (`M_n` is evaluated directly on $\Delta(V^n)$).
  - **`T4-KILL-1` (`s = u_1` random-set collapse):** At $(s_0^k, u_1^{n-k})$ with $k \ge \theta_0 n$ and $s_0 > u_1$, uniform random subsets suffer **exponential energy blowup** $\bigl(\frac{(1+2s_0)\vartheta_7}{7}\bigr)^k = 1.042695^{\theta_0 n}$ (`s_0 = 0.60`) and $1.421857^{\theta_0 n}$ (`s_0 = 1.00`).
  - **`47B` (`T4-C11-1`) & `49B` (`CLOSE_T1_2_WY_U3`):** Zero CG-1 cuts, zero $W(y)/U^3$ norms.

### 1.2 Exact Definition & 4-Line Unconditional Theorem (`[PROVED]`)

For any vertex-transitive graph $G$ with an optimal entrywise-nonnegative Lovász kernel $W_* \succeq 0$ ($W_{*, ii} = 1$, $W_{*, ij} = 0$ on non-edges, $\mathbf{1}^\top W_* \mathbf{1} = |V|^2/\vartheta(G)$), put $W(t) := (1 - t) W_* + t(I + A_G)$ for $t \in [0, 1]$ (on $C_7$, $W(t) = I + s(t) A_{C_7}$ with $s(t) = (1-t)u_1 + t \in [u_1, 1]$; on $\overline{C_7}$, $W_* = I + 0.801937736\,A_2 + 0.356895868\,A_3$; on $G_{27}$, $W_* = I + 0.2\,A_{G_{27}}$). Define the $n$-variate anisotropic soft-core energy on $[0, 1]^n$:
$$M_n(\mathbf{t}) \;:=\; \min_{p \in \Delta(V^n)} p^\top \!\left(\bigotimes_{i=1}^n W(t_i)\right) p, \qquad \Psi_n(\mathbf{t}) \;:=\; \frac{1}{M_n(\mathbf{t})}.$$
For any global minimizer $p^*$ at $\mathbf{t}$, let $q_{\mathbf{t}}(x, y) := p^*(x)p^*(y)\prod_{i=1}^n W(t_i)_{x_i, y_i}/M_n(\mathbf{t})$ be the reversible pair-Gibbs measure, and define the $k$-th coordinate coupling activity (on $C_7$, the exact edge marginal $\mu_k(\mathbf{s}) := \mathbb{P}_{q_{\mathbf{s}}}[d_7(X_k, Y_k) = 1] \in [0, 1]$):
$$\nu_k(\mathbf{t}) \;:=\; t_k\,\frac{\partial_{t_k}\bigl((p^*)^\top \bigotimes_{i=1}^n W(t_i)\,p^*\bigr)}{M_n(\mathbf{t})}.$$
*(For $C_7$ with $s_k = (1-t_k)u_1 + t_k$, this simplifies to $\mu_k(\mathbf{s}) = \mathbb{P}_{q_{\mathbf{s}}}[d_7(X_k, Y_k) = 1] \in [0, 1]$.)*

> **Theorem `M-T4-1a` (Unconditional Coordinate-Staircase Concavity Inequality, `[PROVED]`):**  
> For every graph $G$, every $n \ge 1$, every $k \in \{1, \dots, n\}$, every $t_0 \in (0, 1]$, and **any** global minimizer $p^*$ along the staircase point $\gamma_k(t_0) := (\underbrace{t_0, \dots, t_0}_{k}, \underbrace{0, \dots, 0}_{n-k})$ (no differentiability required!):
> 1. The 1D slice $f_k(t) := M_n(t_0^{k-1}, t, 0^{n-k}) = \min_{p \in \Delta}(A_p + B_p t)$ is a pointwise minimum of nonnegative affine functions ($A_p \ge 0$, $B_p = \frac{\partial}{\partial t}\big|_{t_0} \text{ of } (p)^\top W p$ can have either sign on general $G$, and is **strictly $\ge 0$ on $C_q$ and $G_{27}$** since $W_1 - W_* = (1 - u_1) A_G \ge 0$!), hence **unconditionally positive and concave** on $[0, 1]$!
> 2. Its supporting affine function at $t_0$ lies above $f_k(0)$, giving $f_k(0) \le f_k(t_0) - t_0 f_k'(t_0) = f_k(t_0)(1 - \nu_k(\gamma_k(t_0)))$, and telescoping over $k = 1, \dots, n$ yields (using $M_n(t_0^n) \le M_n(1^n) = 1/\alpha(G^{\boxtimes n})$ whenever $W(t_0) \le W(1)$ entrywise):
> $$\ln\vartheta(G) - \frac{1}{n}\ln\alpha(G^{\boxtimes n}) \;\ge\; \frac{1}{n}\sum_{k=1}^n \left[-\ln\!\bigl(1 - \bar{\nu}_{n, k}(t_0)\bigr)\right] \;\ge\; \frac{1}{n}\sum_{k=1}^n \bar{\nu}_{n, k}(t_0),$$
> where by permutation symmetry of the first $k$ coordinates, $\bar{\nu}_{n, k}(t_0) = \frac{1}{k}\sum_{j=1}^k \nu_j(t_0^k, 0^{n-k})$.  
> On $C_7$ with $s_0 = (1-t_0)u_1 + t_0 \in (u_1, 1]$, since $\nu_k = (1 - u_1/s_0)\mu_k$, this reads:
> $$\ln\vartheta(C_7) - \frac{1}{n}\ln\alpha(C_7^{\boxtimes n}) \;\ge\; \frac{1}{n}\sum_{k=1}^n \left[-\ln\!\Bigl(1 - \bigl(1 - \tfrac{u_1}{s_0}\bigr)\bar{\mu}_{n, k}(s_0)\Bigr)\right] \;\ge\; \left(1 - \frac{u_1}{s_0}\right)\frac{1}{n}\sum_{k=1}^n \bar{\mu}_{n, k}(s_0).$$
> *(Even sharper hybrid: on the `Track M` boundary $\gamma_k(t) = (1^{k-1}, t, u_1^{n-k})$, $\ln(\Psi_{n, k-1}/\Psi_{n, k}) = \int_{u_1}^1 \mu_k(1^{k-1}, t, u_1^{n-k})\frac{dt}{t} \ge \sup_{s_k \in (u_1, 1]} [-\ln(1 - (1 - u_1/s_k)\mu_k(1^{k-1}, s_k, u_1^{n-k}))]$, bypassing any $\beta \to \infty$ kink at $s_k = 1$!)*

*Proof (4 lines):* Fix $k$ and $t_0$. For each $p \in \Delta(V^n)$, $g_p(t) := p^\top (W(t_0)^{\otimes (k-1)} \otimes W(t) \otimes W_*^{\otimes (n-k)}) p$ is affine in $t$ and satisfies $g_p(t) \ge f_k(t)$ on $[0, 1]$, with equality at $t = t_0$ for any minimizer $p^*$. Evaluating at $t = 0$: $f_k(0) \le g_{p^*}(0) = g_{p^*}(t_0) - t_0 g_{p^*}'(t_0) = f_k(t_0)(1 - \nu_k)$. Since $f_k(0) > 0$, we have $0 < 1 - \nu_k$, and taking $-\ln(\cdot)$ yields $\ln(f_k(t_0)/f_k(0)) \ge -\ln(1 - \nu_k) \ge \nu_k$. Summing over $k = 1..n$ telescopes $\sum_k \ln(f_k(t_0)/f_k(0)) = \ln(M_n(t_0^n)/M_n(0^n)) = \ln(\vartheta(G)^n / \Psi_n(t_0^n))$; finally, averaging over all $S_k$ coordinate permutations and applying Jensen's inequality to the **convex** map $x \mapsto -\ln(1 - x)$ gives $\mathbb{E}_{\sigma}[-\ln(1 - \nu_{\sigma(k)})] \ge -\ln(1 - \mathbb{E}_{\sigma}[\nu_{\sigma(k)}]) = -\ln(1 - \bar{\nu}_{n, k})$ unconditionally for any minimizer $p^*$ (and when $p^*$ is $S_k$-invariant, $\nu_k = \bar{\nu}_{n,k}$ directly)! $\square$

*(Double-check on `Cbar_7`: $s_2^* = 0.801937736 < 1$ and $s_3^* = 0.356895868 < 1$, so $W_1 - W_* \ge 0$ entrywise on `Cbar_7` too! Thus `W(t)` is entrywise non-decreasing on ALL 5 calibration graphs: `C_5`, `C_7`, `Cbar_7`, and `G_27`!)*

### 1.3 Explicit Contradiction Theorem (`M-T4-1`)

> **Contradiction Theorem (`M-T4-1`):**  
> **Assume** $\Theta(C_7) = \vartheta(C_7)$. **Then** unconditionally (zero `C_1 >= 0`, zero `LC`, zero `G2`):
> 1. $\Psi_n(\mathbf{s})^{1/n} \to \vartheta(C_7)$ uniformly on the entire hypercube $[u_1, 1]^n$ (in particular, `Track M`'s $\Theta_{\mathrm{mix}}(\theta) \equiv \vartheta(C_7)$ for all $\theta \in [0, 1]$!).
> 2. For **every** $s_0 \in (u_1, 1]$, $\frac{1}{n}\sum_{k=1}^n \bar{\mu}_{n, k}(s_0) \to 0$ — hence along every subsequence, $\bar{\mu}_{n, \lfloor \theta n \rfloor}(s_0) \to 0$ in $L^1([0, 1])$ (and a.e. $\theta \in (0, 1)$ along a further subsequence).
> 3. **Closing Lemma (`Open Lemma T4-1`, the sole remaining obligation):** Prove that for some fixed $s_0 \in (u_1, 1]$ (e.g., $s_0 = 0.60$, where random sets blow up as $1.0427^k$) and some $\theta_0 \in (0, 1)$, $\liminf_{n\to\infty} \frac{1}{n}\sum_{k=\lceil \theta_0 n\rceil}^n \bar{\mu}_{n, k}(s_0) \ge c > 0$ (equivalently: for a constant fraction of $\theta \in [\theta_0, 1]$, the optimal mixed-kernel law on $W_{s_0}^{\otimes \theta n} \otimes W_{u_1}^{\otimes (1-\theta)n}$ carries strictly positive edge-activity density $\bar{\mu}_{n, \theta n}(s_0) \ge c > 0$, because the $n - k$ Lovász coordinates impose exact $B_0$-orthogonality while the $k$ coordinates at $s_0 > u_1$ crush random sets exponentially!). **Then** $\Theta(C_7) \le \vartheta(C_7)\exp(-c(1 - u_1/s_0)) < \vartheta(C_7)$, **contradicting** $\Theta(C_7) = \vartheta(C_7)$!

*(Note: Why is `Open Lemma T4-1` strictly sharper than Route I's `C_1 + SP`? Not only does it delete `C_1 >= 0` and `G2`, it also grants a **free extra constraint**: on the $k$ active coordinates at $s_0$, the remaining $n - k$ coordinates sit strictly at $u_1$ — a partial-$B_0$-orthogonal boundary! Moreover, by `M_{n+r, k} <= M_{n, k} \cdot \vartheta_7^{-r}`, for every fixed $k$ the ratio $n \mapsto \Psi_{n, k}/\vartheta_7^n$ is monotonically non-decreasing, turning `Psi_{n, k}` into an exact monotone phase diagram over $\theta = k/n \in [0, 1]$.)*

### 1.4 Why `M-T4-1` Does NOT Over-Kill True $p = 1$ `C_5^4 KF_chiral` or `C_5^6 I_3^{ch}(f)`

On **every** exact $5^m$-code $I \subseteq C_5^{\boxtimes 2m}$ — whether periodic ($I_5^m$) or **true aperiodic $p=1$ nonlinear (`KF_chiral` `25v`, `I_3^{ch}(f)` `125v`) or $p=5$ (`I_3(f)` `125v`)** — distinct codewords are non-adjacent in at least one coordinate, so $U_I^\top (\bigotimes_{i=1}^{2m} W_{s_i}) U_I \equiv 5^{-m}$ identically on the **entire** hypercube $[u_1(C_5), 1]^{2m}$! Since $M_{2m}(u_1^{2m}) = 5^{-m}$ and $W(t)$ is entrywise non-decreasing, $U_I$ is a **global minimizer at every single point $\mathbf{s} \in [u_1(C_5), 1]^{2m}$**, forcing $\bar{\mu}_{2m, k}(s_0) \equiv 0$ identically for all $k$ and all $s_0 \in [u_1(C_5), 1]$. Zero false positive, verified numerically on `C_5^2` (`mu_1 = mu_2 = 0.00e+00`).

---

## 2. Mechanism 2 (`M-T4-2`): Dual-Scale $W_{1/2}$/$W_{u_1}$ Unit-Cube-Tile Packing Paradox & $w_2$-Filtered Shift Coupling

### 2.1 First, an Exact 3-Line Diagnostic Kill on Naive Route II (`W_B0_frac -> 0`)

Before building `M-T4-2`, observe the exact mathematical reason Move 49B's `W_B0_frac` separates `C_5` (`<= 2.05e-32`) from `C_7` (`0.275–0.484`) — **and why naive Route II ("assume $\Theta = \vartheta \implies$ `W_B0_frac -> 0`") is FALSE!**

For **any** independent set $I_n \subseteq C_q^{\boxtimes n}$ ($q \in \{5, 6, 7\}$), let $f = \mathbf{1}_{I_n}$ ($\mu_C = |I_n|/q^n$), and form the **exact Boolean unit-cube tiling** $S_n := f * \mathbf{1}_{\{0, 1\}^n} \in \{0, 1\}^{\mathbb{Z}_q^n}$ (disjoint because $I_n$ is independent!), density $\mu_S = 2^n \mu_C$, void $W_n := 1 - S_n \in \{0, 1\}^{\mathbb{Z}_q^n}$. In Fourier space, $|\widehat{\mathbf{1}_{\{0,1\}}}(k)|^2 = 2 + 2\cos(2\pi k/q) = 4\cos^2(\pi k/q) = 2\,\widehat{W_{1/2}}(k)$, while $\widehat{W_{u_1}}(k) = 1 + 2 u_1(C_q)\cos(2\pi k/q)$. Define the exact multiplier ratio
$$\frac{\rho_q(k)}{2} \;:=\; \frac{\widehat{W_{1/2}}(k)}{\widehat{W_{u_1}}(k)} \;=\; \frac{1 + \cos(2\pi k/q)}{1 + 2 u_1(C_q)\cos(2\pi k/q)} \qquad \bigl(k \in B_0^{(1)}\bigr).$$
Using Parseval on $f$ ($\frac{1}{q^{2n}}\sum_{\xi\in B_0\setminus\{0\}} \lambda_\xi |\hat{f}(\xi)|^2 = \mu_C(1 - |I_n|/\vartheta_q^n)$) and on $S_n$ ($E_{\mathrm{tot}}(S_n) = \mu_S(1 - \mu_S)$), we obtain the **exact all-$n$ bound (`[PROVED]`):**
$$\mathrm{W\_B0\_frac}(I_n) \;=\; \frac{E_{B_0}(S_n)}{E_{\mathrm{tot}}(S_n)} \;\le\; \frac{(\rho_q / 2)^n \bigl(1 - |I_n|/\vartheta(C_q)^n\bigr)}{1 - \mu_S}, \qquad \frac{\rho_q}{2} := \max_{k \in B_0^{(1)}} \frac{\rho_q(k)}{2}.$$

| Cycle $C_q$ | $u_1(C_q)$ | $k = 0$ | $k = \pm 1$ | $k = \pm 2$ | $\max_{B_0} \rho_q(k)/2$ | Behavior of `W_B0_frac` as $n \to \infty$ |
|---|---:|---:|---:|---:|---:|---|
| **$C_5$** | `0.618034` | `0.894427` | `0.947214` | — ($Z_n$) | **`0.947214 < 1`** | **Decays exponentially to `0` for ALL $I_n \subseteq C_5^{\boxtimes n}$** (even empty/deleted!) |
| **$C_6$** | `0.500000` | `1.000000` | `1.000000` | `1.000000` | **`1.000000` (exact)** | Identically flat ratio on all active modes |
| **$C_7$** | `0.554958` | `0.947905` | `0.959497` | **`1.032481 > 1`** | **`1.032481 > 1`** | **`w_2`-heavy modes amplify exponentially — `W_B0_frac -> 0` is NOT implied by $\Theta = \vartheta$!** |

*(Why: $2\cos^2(\pi k/q)/(1 + 2u_1\cos(2\pi k/q)) > 1 \iff (2u_1 - 1)\cos(2\pi k/q) < 0$. On $C_7$, $u_1 > 1/2$ and $\cos(4\pi/7) < 0$, so **uniquely $k = \pm 2$** gets amplified by `1.032481` per coordinate, while $\pm 3$ gets crushed by $4\cos^2(3\pi/7) = 0.198062$!)*

### 2.2 Origin & Exact Prior-Art Break of `M-T4-2`
- **Cross-domain primitive:** Discrete statistical mechanics of **exact disjoint unit-cube tilings** $S_n = \mathbf{1}_{I_n} * \mathbf{1}_{\{0,1\}^n} \in \{0, 1\}^{\mathbb{Z}_7^n}$ combined with the **dual-scale signed operator $W_{u_1}^{\otimes n} - W_{1/2}^{\otimes n}$** and real-space Boolean shift/antipodal correlations $c_r(S_n) := \mathbb{P}_{y \sim U}[S_n(y + r e_i) = 1 \mid S_n(y) = 1]$ ($r = 1, 2, 3$) — zero SDP, zero Lasserre, zero Lovász dual, zero $U^3$.
- **Exact closed buckets / hidden assumptions broken:**
  - **`B11` (CLP/Tao $\mathbb{F}_7$ total-degree) & `B16` (fractional Haemers $7/2$):** Zero polynomial degree or subspace rank used — exploits the Boolean constraint $S_n^2 = S_n$ (`\|S_n\|_2^2 = 2^n |I_n|`) and signed dual-scale Fourier tilt $W_{u_1}^{\otimes n} - W_{1/2}^{\otimes n}$ (strictly non-submodular!).
  - **`B34` (low-fugacity KP/Dob/FP/Shearer, Pirogov–Sinai `5^d - 3^d`, Bethe/Kikuchi):** Zero Mayer expansion, zero periodic reference crystal, zero uniqueness threshold — acts directly on **any** zero-conflict packing $I_n$ at full density $\vartheta_7^n e^{-o(n)}$.
  - **`B12` & `49B` (`CLOSE_T1_2_WY_U3`):** Zero Gowers-$U^3$ norm (`|u3/l2|` fails to separate `C_7` from `P_4/P_5` or `I_3^{ch}(f)`). Uses **2-point dual-scale $W_{1/2}$ vs $W_{u_1}$** coupled with **exact Booleanity $S_n \in \{0, 1\}^{\mathbb{Z}_7^n}$** and **real-space shift correlations $c_2, c_3$** isolating $w_2(\xi)$ (which `P_4/P_5` cannot fake because `P_4/P_5` are non-binary and `49B` showed `W_B0_frac(P_4/P_5) <= 2.8e-11`!).
  - **`T4-KILL-1` (`s = u_1` random-set collapse):** A random subset $R$ of size $\vartheta_7^n$ violates Booleanity ($R * \mathbf{1}_{\{0,1\}^n} \notin \{0,1\}$; overlaps blow up $\|R * \mathbf{1}_{\{0,1\}^n}\|_2^2$ by $1.4219^n$-scale collisions!), and a random Boolean set $S \in \{0, 1\}^{\mathbb{Z}_7^n}$ of density $\mu_S = 0.947905^n$ fails $\mathbf{1}_{\{0,1\}^n}$-deconvolution ($\mathrm{supp}(B_n^{-1}S) \not\subseteq \{0, 1\}$ and $c_1(S) \approx \mu_S \to 0$ vs. $c_1(S_n) \ge 1/2$!).
  - **`B38, B39, S29-A1.5, ConicSubmultCollapse.lean`:** Non-conic, non-positive-map, non-PSD-hierarchy.
  - **`47C` (`Y_1` $\pm 3$ coupling):** Directly couples `B_0`'s sole surviving carrier ($w_2$-heavy modes, amplified `1.032481` per coordinate!) to the $\pm 3$ wrap modes (crushed `0.198062` per coordinate in $S_n$, yet detected via $c_3(S_n)$ and `S_n`'s kissing/gap statistics!).

### 2.3 Exact Dual-Scale Identity (`[PROVED]`) & Explicit Contradiction Theorem (`M-T4-2`)

Because $S_n = \mathbf{1}_{I_n} * \mathbf{1}_{\{0,1\}^n} \in \{0, 1\}^{\mathbb{Z}_q^n}$ and $\mathbf{1}_{\{0,1\}} * \widetilde{\mathbf{1}_{\{0,1\}}} = 2 W_{1/2}$:
1. **Exact Dual-Scale Conservation Law (`[PROVED]`):** For every independent set $I_n \subseteq C_7^{\boxtimes n}$ ($p_n = \mathbf{1}_{I_n}/|I_n|$), both $p_n^\top W_{u_1}^{\otimes n} p_n = 1/|I_n|$ AND $p_n^\top W_{1/2}^{\otimes n} p_n = \frac{1}{2^n |I_n|}\|S_n\|_2^2 = 1/|I_n|$ hold **simultaneously**. Subtracting cancels $1/|I_n|$ identically:
   $$\sum_{\xi \in B_0 \setminus \{0\}} \frac{\widehat{W_{u_1}^{\otimes n}}(\xi) - \widehat{W_{1/2}^{\otimes n}}(\xi)}{7^n} |\hat{p}_n(\xi)|^2 \;-\; \sum_{\xi \in Z_n} \frac{\widehat{W_{1/2}^{\otimes n}}(\xi)}{7^n} |\hat{p}_n(\xi)|^2 \;=\; 3.5^{-n} - \vartheta_7^{-n} \;<\; 0,$$
   where $\widehat{W_{u_1}}(k) - \widehat{W_{1/2}}(k) = (2u_1 - 1)\cos\frac{2\pi k}{7}$ is **positive** on $\{0, \pm 1\}$ (`+0.1099, +0.0685`) and **negative** on $\{\pm 2, \pm 3\}$ (`-0.0245, -0.0990`).
2. **Exact Real-Space Tile-Kissing & Antipodal-Wrap Projection (`[PROVED]`):** For any axis $i$, the size-biased 1D line occupancy $m_L := |L \cap S_n|/2 \in \{0, 1, 2, 3\}$ satisfies
   $$\mathbb{E}_{\mathrm{sb}}[m_L - 1] \;=\; \frac{1}{|I_n|}\,\mathbf{1}_{I_n}^\top \!\Bigl((J_7 - W_1) \otimes W_{1/2}^{\otimes (n-1)}\Bigr)\mathbf{1}_{I_n} \;\le\; \alpha(C_7) - 1 \;=\; 2,$$
   and the Boolean shift correlations $c_r(S_n) := \frac{1}{n\mu_S}\sum_{i=1}^n \mathbb{P}_{y\sim U}[S_n(y + r e_i)=1 \mid S_n(y)=1]$ satisfy $c_1(S_n) = \frac{1}{2}(1 + \kappa_2) \ge \frac{1}{2}$, while $c_2(S_n)$ and $c_3(S_n)$ probe $\cos(4\pi k/7)$ and $\cos(6\pi k/7)$ (which separate $w_1$ from $w_2$ and $w_3$!).

> **Contradiction Theorem (`M-T4-2`):**  
> **Assume** $\Theta(C_7) = \vartheta(C_7)$, so there exist independent sets $I_n \subseteq C_7^{\boxtimes n}$ with $|I_n| = \vartheta_7^n e^{-\varepsilon_n n}$ ($\varepsilon_n \to 0$) and Boolean cube tilings $S_n = \mathbf{1}_{I_n} * \mathbf{1}_{\{0,1\}^n} \in \{0, 1\}^{\mathbb{Z}_7^n}$ of density $\mu_S = 0.947905^n e^{-\varepsilon_n n}$. **Then** simultaneously:
> 1. *(Exact $W_{u_1}$ $B_0$-budget):* $\frac{1}{\mu_C}\sum_{\xi\in B_0\setminus\{0\}} \frac{\lambda_\xi(u_1)}{7^{2n}}|\widehat{\mathbf{1}_{I_n}}(\xi)|^2 = 1 - e^{-\varepsilon_n n} \le 1$.
> 2. *(No-collapse escape via $w_2$):* On the **$w_2$-bounded cone** $B_0^{<\tau} := \{\xi \in B_0\setminus\{0\} : w_2(\xi) < \tau n\}$ with $\tau < \tau_* := \frac{-\ln 0.959497}{\ln(1.032481/0.959497)} = 0.563985$, **every** mode is exponentially suppressed in $S_n$ ($\frac{E_{B_0^{<\tau}}(S_n)}{\mu_S} \le e^{-c(\tau)n} \to 0$!). Therefore, **any** non-vanishing `W_B0_frac` (as seen in `I_10..I_1120`: `0.275–0.484`!) is **mathematically forced to live at $w_2(\xi) \ge 0.563985 n$** — a giant high-$w_2$ Fourier concentration!
> 3. *(Closing Lemma `Open Lemma T4-2`, the sole remaining obligation):* Prove a Boolean-$S_n$ uncertainty / antipodal-shift incompatibility: no disjoint unit-cube tiling $S_n = \mathbf{1}_{I_n} * \mathbf{1}_{\{0,1\}^n} \in \{0, 1\}^{\mathbb{Z}_7^n}$ of density $0.947905^n e^{-o(n)}$ can simultaneously satisfy (a) $\frac{1}{\mu_S} E_{B_0^{<\tau_*}}(S_n) \to 0$, (b) the $W_{1/2}$–$W_{u_1}$ dual-scale identity, and (c) the $\{0, 1\}$-tile kissing/gap constraint ($c_1(S_n) \ge 1/2$, $m_L \le 3$, and `47C`'s $Y_1$ $\pm 3$ cross-mode coupling linking $w_2 \ge \tau_* n$ to $Z_n$!). **Then** no sequence $I_n$ can achieve $|I_n|^{1/n} \to \vartheta(C_7)$, **contradiction**!

*(Exact check: `r1 = 0.959497163`, `r2 = 1.032480753`, `r1^{1-tau} r2^{tau} = 1 => tau_* = 0.563985`.)*

### 2.4 Why `M-T4-2` Does NOT Over-Kill True $p = 1$ `C_5^4 KF_chiral` or `C_5^6 I_3^{ch}(f)`

1. On **all** $C_5^{\boxtimes 2m}$ codes (including $I_5^m$, **true $p=1$ `KF_chiral` `25v`**, $p=5$ `I_3(f)` `125v`, and **true $p=1$ `I_3^{ch}(f)` `125v`**), there are **no** $w_2$-type active modes in $B_0^{(1)} = \{0, \pm 1\}$! Every active mode satisfies $\rho_5(k)/2 \le 0.947214 < 1$, AND at exact $|I_n| = 5^m$, $E_{B_0}(S_n) = 0$ identically (`<= 2.05e-32`).
2. Thus premise (2) of `M-T4-2` ($w_2(\xi) \ge 0.564 n$ forced by non-vanishing `W_B0_frac`) is **vacuously absent** on $C_5$ (and even on $C_5$ codes with deletions, `W_B0_frac` still decays as $0.947214^n \to 0$!).
3. Note also why we **explicitly did NOT** use `E_sb[m_L] = 2.0` as the invariant: our local sanity probe proved `E_sb[m_L]` drops `2.0000 -> 1.9025 -> 1.8149` from `I_5` to `KF_chiral` to `I_3^{ch}(f)`! Only the exact upper bound $m_L \le \alpha(C_q)$ and exact $W_{1/2}$/$W_{u_1}$ spectral identities hold across all $p=1$ nonlinear codes.

---

## 3. Direct Answers to Q1, Q2 (5-Graph Calibration & Move 50 `wick` Test), and Q3

### Q1 — Integrated Map Across Routes I, II, III

| Route | Core Mechanism | Closed Buckets / Hidden Assumptions Broken | Survives `C_5^4 KF_chiral` (`p=1`) & `C_5^6 I_3^{ch}(f)` (`p=1`)? | Remaining All-$n$ Proof Obligation |
|---|---|---|---|---|
| **Route I** (`s > u_1`) | `M-T4-1`: Anisotropic multi-affine staircase $\gamma_k(t) = (s_0^{k-1}, t, u_1^{n-k})$ (`s_0 = 0.60` or `Track M` boundary) | Deletes **`C_1 >= 0` & `G2`**! Breaks `T4-KILL-1` (`1.0427^{\theta_0 n}`), `B20–B26, B41–B42, B45`, `socratic_step23`, `M42-B`, `B16/B38/B39/S29-A1.5/ConicSubmultCollapse` | **YES** (`M_{2m}(\mathbf{s}) \equiv 5^{-m}` flat on $[u_1(C_5),1]^{2m}$, $\bar{\mu} \equiv 0$) | `Open Lemma T4-1`: prove $\liminf_n \frac{1}{n}\sum_{k=\lceil \theta_0 n\rceil}^n \bar{\mu}_{n,k}(s_0) \ge c > 0$ |
| **Route II** (`W_B0` + integrality + `Y_1 ±3`) | **Corrected by §2.1!** Naive `W_B0_frac -> 0` is **FALSE** on $C_7$ ($\rho_7/2 = 1.0325 > 1$ at $k = \pm 2$). Must target **`\lambda_\xi`-weighted** or **$w_2(\xi) \ge 0.564 n$** tail! | Breaks `49B` (`CLOSE_T1_2_WY_U3`) & `B12` by isolating $k = \pm 2$ amplification + `47C` $Y_1$ $\pm 3$ off-`B_0` coupling | **YES** ($\rho_5/2 = 0.9472 < 1$; $E_{B_0} \equiv 0$ on all exact $C_5^{2m}$ codes) | Prove no binary hard-core set at $\vartheta_7^n e^{-o(n)}$ can satisfy $\lambda_\xi$-weighted $B_0$ budget + $Y_1$ $\pm 3$ coupling (`S2` bridge) |
| **Route III** (`M-T4-2`, outside I–II) | Dual-scale $W_{1/2}/W_{u_1}$ exact unit-cube-tiling paradox ($S_n = \mathbf{1}_{I_n} * \mathbf{1}_{\{0,1\}^n} \in \{0,1\}^{\mathbb{Z}_7^n}$) + Boolean $c_2, c_3$ shift correlations | Breaks `B11`, `B16`, `B34`, `B12`, `49B`, `T4-KILL-1`, `B38/B39/S29-A1.5/ConicSubmultCollapse` (uses $S_n^2 = S_n$ & dual-scale signed tilt, no SDP/rank/$U^3$) | **YES** (`B_0` decays as $0.9472^n$ for ALL $C_5$ IS; $W_{1/2}/W_{u_1}$ exact) | `Open Lemma T4-2`: prove $w_2$-tail $w_2(\xi) \ge 0.564 n$ + $c_2, c_3$ incompatible with $\{0,1\}$-tiling density $0.9479^n e^{-o(n)}$ |

*Brief note on other candidate families screened and rejected here (zero wasted cycles):* Naive Galois norms of $L_I(y; u_1) - 1$ (`Thm S42` / `Stage 36 T1.4` Liouville barrier); bare Lee–Yang real-rootedness (`B28`, `Stage 37 P2_2`); `Phi_EOT` Schrödinger bridge (`stage21` `C_{19}^2/C_{25}^2` kill); bare Borell–Lieb reverse-HC on $K_{u_1}^3$ (`Stage 31 Thm 31-1B.1`); 1-ball DJPR / TRW (`Stage 38 D7-2`: `4.6667^n` / `3.5^n`); MLSI heat flow (`seminar4`: wrong sign).

### Q2 — 5-Graph Calibration Table & Zero-Matmul Move 50 `wick` Kill-Test

#### 5-Graph Calibration Predictions (`assert len(periods) == 1` mandatory on chiral controls!)

| Mechanism | 1. `C_5` (`vt = 2.236068`) | 2. TRUE `C_5^4 KF_chiral` (`25v`, `p=1`) | 3. TRUE `C_5^6 I_3(f)` (`p=5`) / `I_3^{ch}(f)` (`p=1`, `125v`) | 4. `W32.3` / `Cbar_7` (`vt = 2.109916`, `alpha(sq)=4`) | 5. Haemers `G_27` (`alpha=6, Theta=7, vt=9`) |
|---|---|---|---|---|---|
| **`M-T4-1`** (Anisotropic staircase, $t_0 \in (0, 1]$) | $\Psi \equiv \sqrt{5}$, $\bar{\mu} \equiv 0$ identically | $\Psi_{4,k}(s_0) \equiv 25$, $\bar{\mu}_{4,k} \equiv 0$ (`<= 1e-12`) | $\Psi_{6,k}(s_0) \equiv 125$, $\bar{\mu}_{6,k} \equiv 0$ (`<= 1e-12`) | Valid UB (not mult. $\phi$): `W_* = I+0.8019A_2+0.3569A_3`; `Cbar_7^2` (`4.4517 -> 4.0000`) gives $\bar{\nu} > 0$, never `< 2.0566` | `W_* = I + 0.2 A`; `s_0=0.25` blowup `1.1667^k`, `s_0=0.50` `2.0^k`; $\Psi(G_{27}^1)$ drops `9 -> 6` with $\bar{\nu} > 0$! |
| **`M-T4-2`** ($W_{1/2}/W_{u_1}$ tile paradox + $w_2$-tail + $c_2, c_3$) | $\rho_5/2 \le 0.9472 < 1$; $E_{B_0} \equiv 0$ (`1e-32`) | $E_{B_0} \equiv 0$ (`<= 1e-31`); $S_4$ Boolean; `E_sb_m = 1.9025 <= 2` | $E_{B_0} \equiv 0$ (`<= 1e-31`); $S_6$ Boolean; `E_sb_m = 1.8149 <= 2` | Not applicable to $\{0,1\}^n$-box; `Cbar_7` dual uses clique-cover `W_*` ($m_L \le \alpha(\overline{C_7}) = 2$) | Not a cycle; generalizes to clique-partitioned `S_n` where `W_B0 = 0` on exact 6-set? Test $\alpha = 6 < 9$ via $\rho_{G_{27}}$ |

#### Concrete Zero-Matmul Move 50 Kill-Test on `wick` (32c CPU, `CUDA_VISIBLE_DEVICES=""`, `AST 0`!)

**Single fused script (estimated `< 5 min` on `wick` 32c CPU, pure 1D cyclic stencil + `Rader-5`/`Rader-7` butterflies + `uint8` bitshifts/popcount, zero matmul, reusing `m49b`'s `apply_ws_1d` edited to accept per-axis `double s[n]`):**

1. **Test 50-T4-1 (`M-T4-1` Anisotropic Staircase Scaling, `C_7^{2..6}`, `s_0 in {0.58, 0.60, 0.75, 1.00}` + `Track M` boundary `(1^k, u_1^{n-k})`):**
   - Compute exact KKT-certified `M_n(s_0^k, u_1^{n-k})` and $\bar{\mu}_{n, k}(s_0)$ for ALL $k = 1..n$ at $n = 2, 3, 4, 5, 6$ (plus `C_5^2, KF_chiral p=1, I_3^{ch}(f) p=1`, `Cbar_7^{2,3}`, and `G_27^1`), and compute the exact staircase RHS $B_n(s_0) := \frac{1}{n}\sum_{k=1}^n [-\ln(1 - (1-u_1/s_0)\bar{\mu}_{n,k}(s_0))]$ and proportional tail $B_n^{\theta_0}(s_0)$ ($\theta_0 = 0.5$).
   - **Binary PASS / KILL threshold:**
     - **PASS (`ADVANCE M-T4-1`):** `KF_chiral`/`I_3^{ch}(f)` give $\max |\bar{\mu}| \le 10^{-10}$, `G_27` gives $B_1(0.50) > 0.15$, **AND** on `C_7^{2..6}` at `s_0 = 0.60` the proportional-tail staircase lower bound $B_n^{0.5}(0.60)$ stays **non-decaying** (`>= 0.008` and $B_6^{0.5} / B_4^{0.5} \ge 0.85$, or $\bar{\mu}_{n, \lfloor n/2\rfloor}(0.60)$ stays **bounded away from `0`**, `>= 0.08` across $n = 4, 5, 6$)!
     - **KILL (`CLOSE M-T4-1` as empirical floor):** If $\bar{\mu}_{n, \lfloor n/2\rfloor}(0.60)$ drops monotonically with ratio $\le 0.75$ per step (e.g., `0.15 -> 0.11 -> 0.08 -> 0.05` heading toward $0$ faster than $1/n$) **OR** if $\Psi_{n, \lfloor n/2\rfloor}(1.0)^{1/n}$ rises past `3.29` already by $n = 6$ (closing the gap toward `3.3177` rapidly!).
2. **Test 50-T4-2 (`M-T4-2` Exact $w_2$-Distribution of `W_B0_frac` + $S_n$ Boolean Shift Correlations `c_1, c_2, c_3`, `I_2..I_8`):**
   - For `C_7` witnesses `I_10, I_33, I_108, I_367, I_1120, I_3686, I_12143` (and `C_5^2 I_5`, `KF_chiral p=1`, `I_3(f) p=5`, `I_3^{ch}(f) p=1`, plus size-matched random-MIS nulls!): run exact `Rader-7`/`Rader-5` DFT of $S_n = \mathbf{1}_{I_n} * \mathbf{1}_{\{0,1\}^n}$ (up to $n=6$ exact; $n=7,8$ via zero-matmul hash/MC sampling of $S_n$ shifts + exact `c_1, c_2, c_3` via direct pair loop over $I_n$!). Measure: (a) fraction of `B_0` energy of $S_n$ in **`w_2(\xi)/n >= 0.564`** vs **`w_2(\xi)/n < 0.564`**; (b) `B_0`-only $\lambda_\xi$-weighted excess $1 - |I_n|/\vartheta_7^n$ split by $w_2/n$; (c) exact `c_1, c_2, c_3` and `E_sb[m_L]`.
   - **Binary PASS / KILL threshold:**
     - **PASS (`ADVANCE M-T4-2`):** Across `I_10..I_1120`, `>= 80%` of `E_{B_0}(S_n)` sits at $w_2(\xi)/n \ge 0.564$ (confirming our exact §2.1 amplification prediction!) **AND** `c_2(S_n), c_3(S_n)` show a sharp, monotone, non-decaying deviation (`>= 3x` random-MIS null gap) that stays `0` (exact product prediction) on `C_5` controls.
     - **KILL (`CLOSE M-T4-2`):** If `E_{B_0}(S_n)` in $w_2/n < 0.564$ remains `>= 20%` and decays monotonically only as `1 - |I_n|/vt_7^n`, **OR** if `c_2(S_n), c_3(S_n)` converge monotonically to size-matched random-MIS nulls as $n = 2 \to 8$ (no structural tiling rigidity left to contradict!).

*(Note: Both tests also trivially run a single-seed check verifying `m_n(s_0^k, u_1^{n-k})` is strictly super-product vs $I_n$ on `C_7` and exact on `C_5`.)*

### Q3 — Equality Counter-Hypothesis (Trying Hardest to Break My Own Mechanisms!), `s_c = 1.0`, and `S4` Pivot

1. **Sharpest counter-construction trying to break `M-T4-1` (Route I & anisotropic staircase):**
   Assume $\Theta(C_7) = \vartheta(C_7)$. Because `NonPerronBarrier.lean` forbids any **fixed** finite-state periodic ground state from hitting $\vartheta_7$, the sharpest adversary is a **growing-block non-periodic near-code family** $I_n \subseteq C_7^{\boxtimes n}$ built from successive rational Diophantine convergents of $\log_7 \vartheta(C_7) = [0; 1, 1, 1, 1, 1, 1, 5, \dots]$ — e.g., $d_m = 13, 81, \dots$ (`8/13` is `17×` closer to $\log_7\vartheta_7$ than `3/5`!) glued with slowly growing non-periodic boundary slack so that $|I_n| = \vartheta_7^n \exp(-\varepsilon_n n)$ with $\varepsilon_n = \Theta(1/\log n)$ (or $\Theta(n^{-\gamma})$).
   - **How it defeats BOTH Route I AND `M-T4-1` simultaneously:** Simply plug $p = U_{I_n}$ into $M_n(\mathbf{s})$! Since $I_n$ is zero-conflict, $p^\top (\bigotimes_i W_{s_i}) p = 1/|I_n| = \vartheta_7^{-n} e^{\varepsilon_n n}$ for **every** $\mathbf{s} \in [u_1, 1]^n$! Hence $\Psi_n(\mathbf{s})^{1/n} \ge \vartheta_7 e^{-\varepsilon_n} \to \vartheta_7$ **uniformly on $[u_1, 1]^n$**, forcing $\frac{1}{n}\sum_{k=1}^n \bar{\mu}_{n, k}(s_0) \le \frac{\varepsilon_n}{1 - u_1/s_0} \to 0$ and $\Delta_n(s) \le F_s(\Lambda_n(s)) \to 0$ a.e. on $(u_1, 1)$ — **with ZERO contradiction to `M-T4-1a`!** Notice `M-T4-1` **does NOT rule this out** unless `Open Lemma T4-1` proves a structural obstruction against $I_n$ itself (and note a finite-$n$ warning: at $n = 2..6$, `C_7` has a `10%` fill gap $R_d \approx 0.90$, whereas `8/13` only kicks in at $d \ge 13$!).

2. **Sharpest counter-construction trying to break Route II & `M-T4-2` (`W_B0_frac`):**
   - **Exact finite-$n$ kill of naive `W_B0_frac = 0`:** Deleting a single hyperplane `u_1 = 0` from exact `C_5^4` `I_5^2` (`25v -> 20v`) **or** true `p=1` `KF_chiral` (`25v -> 20v`) preserves the asymptotic rate $\lim_{k\to\infty} (\frac{4}{5}\cdot 5^k)^{1/(2k)} = \sqrt{5}$ while jumping `W_B0_frac` instantly from **`2.8e-31` to `0.284037`**! *(And on $C_5$, our §2.1 theorem caps it at $0.947214^n \to 0$ as $n \to \infty$.)*
   - **Exact all-$n$ kill of naive Route II (`W_B0_frac -> 0` under $\Theta(C_7) = \vartheta(C_7)$) AND stress-test of `M-T4-2`:** On $C_7$, take **any** near-code family $I_n$ with $|I_n| = \vartheta_7^n e^{-\varepsilon_n n}$ where $\varepsilon_n n \to \infty$ (even $\varepsilon_n = 1/n^{1/2}$!). Then $1 - |I_n|/\vartheta_7^n = 1 - e^{-\sqrt{n}} \to 1$! Because `k = ±2` has multiplier ratio **`1.032481 > 1`**, putting merely an $O(1.032481^{-n})$ fraction of the $\lambda_\xi$-weighted `B_0` budget onto modes with $w_2(\xi) \approx n$ (leaving `99.999%` of the $\lambda_\xi$-weighted budget in $w_1/w_0$ or $Z_n$!) **keeps unweighted `W_B0_frac` at $\Omega(1)$ (e.g. `0.35`) for ALL $n \to \infty$** — while simultaneously satisfying exact Booleanity $S_n \in \{0, 1\}^{\mathbb{Z}_7^n}$, `m_L <= 3`, `c_1 >= 1/2`, AND $|I_n|^{1/n} \to \vartheta_7$!
   - **Brutal honesty verdict on `M-T4-2`:** Unless `Open Lemma T4-2` rules out a tiny $1.032481^{-n}$ $\lambda_\xi$-weighted leak into $w_2 \approx n$ (e.g., via `47C`'s $Y_1$ $\pm 3$ coupling or real-space Booleanity forcing `c_2, c_3` rigidity), `M-T4-2` can be evaded by the exact same growing-block non-periodic near-code family. **Both** `M-T4-1` and `M-T4-2` cleanly compress the entire $\Theta(C_7) < \vartheta(C_7)$ proof into sharp, non-conic, random-set-immune lemmas — neither magically bypasses the fundamental $d \ge 13$ non-periodic near-code adversary!

3. **Why `I_3686` (`d = 7`) and `I_12143` (`d = 8`) have exact code-KKT detachment threshold `s_c = 1.000000` (Exact 1-Line Lemma!):**
   For any maximal independent set $I \subseteq C_7^{\boxtimes n}$, $p = U_I$ satisfies the KKT condition for $p^\top W_s^{\otimes n} p$ iff $\forall y \notin I,\; L_{I, s}(y) := \sum_{x \in I \cap N(y)} s^{a(x, y)} \ge 1$.
   - If a vertex $y \notin I$ has $k = |I \cap N(y)| \ge 2$ neighbors in $I$, then $L_{I, 1-\epsilon}(y) \ge k(1-\epsilon)^n > 1$ for sufficiently small $\epsilon > 0$, so $y$ **never** forces $s_c = 1.000000$.
   - Conversely, if $I$ contains **even a single 1-tight external vertex** $y_0 \notin I$ ($|I \cap N(y_0)| = 1$, unique blocker $x_0$ at Hamming distance $a \ge 1$), then $L_{I, s}(y_0) = s^a < 1$ for **every** $s < 1$, forcing **`s_c(I) = 1.000000` identically**!
   - Thus `s_c = 1.000000` on `I_3686` and `I_12143` is **not** a mystical equality signal — it is a direct algebraic consequence of `ext_1 > 0` (`ext_1 = 5, 3, 4, 8, 620, 1261` across `I_2..I_7`, vs. `ext_1 = 0` and $L_{I, u_1} \equiv 1 \implies s_c = u_1$ on all exact $C_5^{2k}$ codes including `KF_chiral` and `I_3^{ch}(f)`!). *(Check: Move 49B's `kkt@0.56 = 2.297e-4` on `I_3686` and `7.074e-5` on `I_12143` measure the worst-violating site $(1 - L_{I, 0.56}(y_0))/|I|$, i.e., $\min_{y\notin I} L_{I, 0.56}(y) = 0.1533$ and $0.1410$ — multi-coordinate low-occupancy sites; exact `s_c = 1.000000` is forced strictly by `ext_1 > 0`!)*

4. **Concrete `S4` Pivot Away From $H$-Fibered `Q_H^+` Coset-Lifting:**
   Move 49A proved `(Q_H^+)^2 in [17, 20] < 21`, `Q_H^+ × C_7^2 = 43` (lift `301 < 336`), `Q_H^3` stalled at `84` (`< 21^{3/2} = 96.23`), and `loc_sadd_cond` declined **monotonically** `0.2763 -> 0.2452` on `I_3..I_8` (below uniform `6/22 = 0.2727` and random-MIS nulls `0.2621–0.2650`). Real optimal $C_7^d$ packings actively **avoid** the `6` antipodal `S_add` edges rather than locking onto $H = \langle(1,2,3)\rangle$ cosets! `S4` should pivot to:
   1. **Unfibered `8/13`-Diophantine-resonance & growing-state 7-layer gluing at `d = 9..13`:** Bypass fixed `49v` $H$-quotients completely; measure whether `loc_sadd_cond` continues dropping below `0.24` on `I_9, I_10, I_13` (and non-periodic `d = 700 C23` slices), and search directly for non-periodic multi-axis 7-layer gluings that break past the `d = 5` `99.2%`-frozen mod-5 reset (`(367/3)^{1/4} = 3.3257 > vt_7`).
   2. **Zero-`S_add` / anti-`Q_H^+` motif test:** Rather than adding `6` antipodal edges (`Q_H^+`), extract the exact low-`S_add` quotient/local graph structure preferred by `I_7/I_8/I_10` — and keep plain `Q_H` (NOT `Q_H^+`) strictly as a pure one-way theoretical benchmark (`Theta(Q_H) = vt(Q_H) => Theta(C_7) = vt(C_7)`).
   3. **Cross-seam bridge (`S4 × S2`):** Check `48A`'s custom 32c C99/OpenMP $B_3$-symmetric ADMM solver on `Cbar_7^3` / `C_7^3` first — because any `S2` dual certificate reveals whether `47C`'s `Y_1` $\pm 3$ cross-modes suppress or favor the `S_add` antipodal class!

---

*Memo complete (`04_T4_conv12_provocateur_contradiction.md`). Zero other files touched; all local sanity checks ran single-threaded `-B -W error` with `CUDA_VISIBLE_DEVICES=""` and zero matmul.*

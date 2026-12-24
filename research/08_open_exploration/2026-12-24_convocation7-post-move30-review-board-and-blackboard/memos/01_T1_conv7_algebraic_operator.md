# Chair T1 Memo — Algebraic & Operator-Algebraic Synthesis (Convocation 7)

_Chair: **T1 (Algebraic & Operator-Algebraic Theorist)** · Date: 2026-12-24 · Targets: **Paradox 2** (`H_9 <= C_7` Schrijver limit & `Thm 30B-1` collapse) and **Buckets 16, 38, 39** (non-PSD / non-positive-map / non-rank asymptotic spectrum points, $\Theta_{\mathrm{tr}}$, $\Theta_{qc}$, `Q_H`)._

---

## 0. Preliminary Exact Result: Universal Collapse of Theorem 30B-1 (`Proposition T1-0`)

Before introducing `T1-1` and `T1-2`, we settle Move 30B's 11/11 empirical collapse ($\vartheta'_{\mathrm{sand}} = \vartheta'_{\mathrm{hsand}} = \vartheta'$) with a two-line universal proof:

> **Proposition T1-0 (Exact Universal Collapse of Theorem 30B-1).** For *every* graph $H$,
> $$\vartheta'(H) = \vartheta'_{\mathrm{sand}}(H) = \vartheta'_{\mathrm{hsand}}(H).$$
> *Proof.* For any feasible $(X, Z)$ of $\vartheta'_{\mathrm{hsand}}(H)$, the entrywise constraint $|X_{ij}| \le Z_{ij}$ (or $-Z_{ij} \le X_{ij} \le Z_{ij}$ in the real version) forces **$Z_{ij} \ge 0$ for all $(i,j)$**. Combined with $Z \succeq 0$, $\operatorname{tr}(Z) = 1$, and $Z|_{E(H)} = 0$, the dominating matrix $Z$ is itself a feasible Schrijver primal of $H$. Hence $\langle J, X \rangle = \sum_{i,j} \operatorname{Re}(X_{ij}) \le \sum_{i,j} Z_{ij} = \langle J, Z \rangle \le \vartheta'(H)$. $\square$

- **Diagnostic consequence:** In `Move 30B`, `H_9`'s active `(Z+X>=0)` dual `0.089414 = 0.178819 / 2` arises directly from this exact primal collapse (forcing $Z = X$ and splitting $R_{14}$ symmetrically across $Z \pm X \ge 0$). Any single-copy operator sandwich that strictly lower-bounds $\vartheta'_\infty(H) := \lim_{k\to\infty} \vartheta'(H^{\boxtimes k})^{1/k} > \vartheta'(H)$ **must** allow negative entries in the dominating matrix $Z$ (or operate genuinely on $k \ge 2$ copies).

---

## 1. Mechanism `T1-1` — Signless-Laplacian $\beta$-Criticality Barrier & Multi-Copy Non-Diagonal `odd-F_1` Parity Dual for $\vartheta'_\infty(H_9)$

- **Scope tag:** `H_9/H_12 asymptotic` (diagnostic separation theorem for $\vartheta'_\infty(H) \in [\vartheta'(H), \vartheta(H)]$; **cannot** directly prove $\Theta(C_7) < \vartheta(C_7)$ via $\vartheta'$ alone because $X_0(C_7) \ge 0 \implies \vartheta'(C_7^{\boxtimes k}) = \vartheta(C_7)^k$ for all $k$, and $C_7 \le H \implies \vartheta(C_7) = \vartheta'(C_7) \le \vartheta'(H)$).
- **Broken closed bucket(s) & hidden assumption:** Escapes **Bucket 38** (sub-/super-PSD sandwich) and **Bucket 39** (finite positive-map cone factorization) by dropping the single-copy conic sandwich $Z \ge |X|$ (Proposition T1-0) and analyzing the non-multiplicative asymptotic limit $\vartheta'_\infty(H) := \sup_{k \ge 1} \vartheta'(H^{\boxtimes k})^{1/k}$ directly in the multiplicative negative-orthonormal dual where $(Q_1)_{ij} = -\alpha < 0$ breaks Kronecker sign positivity on even-cardinality $F_1$-tuples.

### 1.1 Exact Equations & Proven Barrier (`Proposition T1-1a`)

In Schrijver's multiplicative dual,
$$\vartheta'(H) = \min \big\{ t : Q \succeq 0,\, Q - J \succeq 0,\, Q_{ii} = t,\, Q_{ij} \le 0 \text{ on } \overline{E}(H) \big\} = \min \Big\{ \max_i \frac{1}{(c^T u_i)^2} : \|c\|=\|u_i\|=1,\, u_i^T u_j \le 0 \text{ on } \overline{E}(H) \Big\}.$$
1. **Exact negative-entry necessity:** Let $X_0$ be an optimal Lovász primal of $H$. For **any** $k \ge 1$, a Schrijver dual $Y_k = J_k + R_k + T_k$ ($R_k \ge 0$ on $\overline{E}(H^{\boxtimes k})$, $T_k$ free on $E(H^{\boxtimes k})$) achieves $\lambda_{\max}(Y_k) < \vartheta(H)^k$ **only if**
   $$\langle R_k, X_0^{\otimes k} \rangle = \langle Y_k - J_k, X_0^{\otimes k} \rangle \le \lambda_{\max}(Y_k) - \vartheta(H)^k < 0.$$
   For $H_9$, $X_0$ has rank 4 and **only one negative non-edge orbit** $F_1 = \{[1,4]\}$ (`X_0[1,4] = -0.017122`, `X_0[1,1] = X_0[4,4] = 0.028201`). Moreover, $P_{X_0} E_{14} P_{X_0}$ is **strictly indefinite** on $\operatorname{range}(X_0)$ with spectrum `[-0.57260, 0, 0, +0.04073]` (`tr(X_0 E_14) = -0.034243`; `eigs(X_0^{1/2} E_14 X_0^{1/2}) = [-0.04532, 0, 0, +0.01108]`). Thus $\langle R_k, X_0^{\otimes k} \rangle < 0$ **requires** mass on pairs with an **odd** count of $F_1$-coordinates — explaining Move 29B's `97.9%` (`H_9^2`) and `95.8%` (`H_9^3`) single-$F_1$ dominance and `(F_1, F_1) = 0.0000` (`0.002%`).

2. **Exact $\beta$-criticality functional & Signless-Laplacian Barrier:** For any non-edge weight matrix $R \ge 0$ supported on $\overline{E}(H)$ with degree matrix $D_R = \operatorname{diag}(R\mathbf{1})$, define
   $$\tau_\beta(H) := \min_{\substack{R = R^T \ge 0,\ \operatorname{supp}(R)\subseteq \overline{E}(H) \\ T = T^T,\ \operatorname{supp}(T)\subseteq E(H)}} \lambda_{\max}\!\big(J + T + R + \beta D_R\big).$$
   If one cancels the even-parity positive entries $(Q_1^{\otimes k})_{uw} = (-\alpha)^{2j} \prod_{s\notin R} Q_1[u_s,u_s]$ on $F_1^{2j}$ using the rank-1 PSD projectors
   $$S_{2j} := \sum_{\substack{|S|=2j,\ A\sqcup B=S \\ |A| \text{ even/odd}}} (e_1^A e_4^B - e_4^A e_1^B)(e_1^A e_4^B - e_4^A e_1^B)^T \succeq 0,$$
   every vertex $v$ with $m = m(v)$ coordinates in $\{1,4\}$ receives diagonal multiplier
   $$\sum_{j=0}^{\lfloor m/2 \rfloor} \binom{m}{2j} \alpha^{2j} (t - \beta\alpha)^{m-2j} = \frac{(t + (1-\beta)\alpha)^m + (t - (1+\beta)\alpha)^m}{2},$$
   which stays $\le t^m$ for **all** $m \le k$ and all $k \ge 1$ iff $\beta \ge 1$.

> **Proposition T1-1a (Exact Signless-Laplacian Barrier for $\tau_1$).** For *every* graph $H$, $\tau_1(H) = \vartheta(H)$ identically.
> *Proof.* $L_R^+ := D_R + R = \sum_{ij\in\overline{E}} R_{ij}(e_i+e_j)(e_i+e_j)^T \succeq 0$. For any optimal Lovász primal $X_0 \succeq 0$, $\lambda_{\max}(J+T+L_R^+) \ge \langle J+T+L_R^+, X_0 \rangle = \vartheta(H) + \langle L_R^+, X_0 \rangle \ge \vartheta(H)$. $\square$

### 1.2 Live-Verified Table (Local Mac, `CLARABEL`, `tol = 1e-10`)

| Graph | $\vartheta(H)$ | $\vartheta'(H)$ | $|F_1|$ | `|neg(X_0)|` | $\beta_{\mathrm{crit}}(R^*)$ | `max_single` | $\tau_1(H)$ | Drop $\vartheta - \tau_1$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `H_8` | `3.3016943` | `3.3016943` | `0` | `0` | — | — | `3.3016943` | `0` |
| `P29_12` | `3.3063519` | `3.3038907` | `2` | `2` | `0.30521` | `0.37074` | `3.3063519` | `+4.3e-10` |
| `P37_12` | `3.3085185` | `3.3085185` | `9` | `1` | `0.00467` | `0.19647` | `3.3085185` | `+3.2e-11` |
| **`H_9`** | `3.3135386` | `3.3085185` | `1` | `1` | **`0.60712`** | **`0.60712`** | `3.3135386` | `-1.6e-10` |
| `H_12b` | `3.3140877` | `3.3109304` | `7` | `1` | `0.02827` | `0.51572` | `3.3140877` | `+2.6e-10` |
| `H_12` | `3.3147235` | `3.3109304` | `9` | `2` | `0.02089` | `0.22537` | `3.3147235` | `+2.6e-11` |

*(On `H_9`: $\tau_{0.00} = 3.3085185$, $\tau_{0.30} = 3.3117302$, $\tau_{0.50} = 3.3130250$, $\tau_{0.60} = 3.3135207 < \vartheta(H_9)$, $\tau_{0.70} = \tau_{1.00} = 3.3135386$. Note $\beta_{\mathrm{crit}} = \frac{-2 X_0[1,4]}{X_0[1,1]+X_0[4,4]} = 0.607123$.)*

### 1.3 Proposed Non-Diagonal Escape (`T1-1`)

Because scalar diagonal rank-1 cancellation is sealed at $\beta = 1$ by Proposition T1-1a, the **genuinely open** operator-algebraic object on Paradox 2 is the pair:
1. **Exact `odd-F` vs `single-F` asymptotic Lovász sequence:**
   $$\vartheta'_{\mathrm{odd}, k}(H; F) := \vartheta\!\big(H^{\boxtimes k} + \mathrm{odd}\text{-}F\big)^{1/k}, \qquad \vartheta'_{\mathrm{sgl}, k}(H; F) := \vartheta\!\big(H^{\boxtimes k} + \mathrm{single}\text{-}F\big)^{1/k},$$
   where $\mathrm{odd}\text{-}F$ adds edges on all pairs $(u,w) \in \overline{E}(H^{\boxtimes k})$ with an odd number of coordinates in $F$. Notice that $\vartheta'(H^{\boxtimes k})^{1/k} \le \vartheta'_{\mathrm{odd}, k}(H; F)$ strictly whenever $R_k$ puts mass only on odd-$F$ pairs (true to `95.8–97.9%` on `H_9^{2,3}`).
2. **Non-diagonal $k$-copy cancellation ratio $\beta_{\mathrm{eff}}(H^{\boxtimes k}; F)$:** Replace $S_2$ with a *general* PSD operator supported on $\overline{E}(H^{\boxtimes 2})^c$ (using free edge entries of $H^{\boxtimes 2}$ and vertex slack on $\{1,4\}^2$!) to absorb $Q_1(\alpha)^{\otimes 2}$ on $F_1^2$, and measure the effective diagonal cost $\beta_{\mathrm{eff}}$ per unit of $\alpha$.
   - *Key observation on `H_9` primal masking:* Masking `single-F_1` directly on $X_0^{\otimes k}$ gives `k=1: min_eig = -0.008245, ||W_1||_1 = 1.016490, sum = 3.347782` and `k=2: min_eig = -0.003601, ||W_2||_1 = 1.033692, sum = 11.208817` (`||W_2||_1 \approx ||W_1||_1^2`, so naive spectral truncation yields `sum/||W||_1 = 3.29347 < \vartheta(H_9)`).

- **Calibration check:** `C_5^2 G1`: $X_0(C_5^2) \ge 0$, `|neg|=0`, $\vartheta'_\infty(C_5) = \sqrt{5}$. `C_7`: $X_0(C_7) \ge 0$, `|neg|=0`, $\vartheta'_\infty(C_7) = \vartheta(C_7) = 3.317667$. `W32.3`: $\vartheta'(C_7)\vartheta'(\overline{C_7}) = 7.0$ (exact). `G_27`: `|neg|=0`, $\vartheta'(G_{27}) = \vartheta(G_{27}) = 9.0$. `H_9`: $\vartheta'(H_9) = 3.308519 < 3.313539$, $\vartheta'(\overline{H_9}) = 3.0$, $\vartheta'(H_9)\vartheta'(\overline{H_9}) = 9.9256 > 9$.
- **Sharpest weakest-lemma falsifier (`< 10 s` local Mac, single-threaded):** Compute exact `B_2`-reduced (`343` orbits, `< 0.5 s` in `CLARABEL`) $\vartheta(H_9^{\boxtimes 2} + \mathrm{single}\text{-}F_1)^{1/2}$ vs $\vartheta'(H_9^{\boxtimes 2})^{1/2}$ AND solve for $\beta_{\mathrm{eff}}(H_9^{\boxtimes 2}; F_1)$ with $Q_2 = Q_1(\alpha)^{\otimes 2} + S_2$ ($S_2 \succeq 0$, $(S_2)_{F_1^2} \le -\alpha^2$). **Refutation criterion for `T1-1`:** if $\beta_{\mathrm{eff}}(H_9^{\boxtimes 2}; F_1) \ge 1$ (locked by $2\times 2$ Cauchy–Schwarz on $\{(1,1),(4,4)\}$ and $\{(1,4),(4,1)\}$ even with all $H_9^2$ edge entries free), then **no** $k=2$ single-$F_1$ dual can beat $\vartheta(H_9)$ asymptotically and Paradox 2 shifts to whether $R_k$'s secondary `2.1% -> 4.2%` non-$F_1$ mass stabilizes or extinguishes.
- **Future `wick` 32-core plan (`CUDA_VISIBLE_DEVICES=""`):** Extend `move29b`'s exact `B_k`-orbit reduction to **`H_9^4`** (`dim = 6,561`, `B_4` orbits via `uint8 Z/256Z` bitmask encoding of vertex tuples + XOR/popcount $F_1$-cardinality classifier `r(u,w)` across all 32 CPU cores) to measure `vt'(H_9^4)^{1/4}`, `vt(H_9^4 + odd-F_1)^{1/4}`, and `vt(H_9^4 + single-F_1)^{1/4}` — testing whether `k * (vt(H_9) - vt'(H_9^k)^{1/k})` (`0.0050 -> 0.0098 -> 0.0143` for `k = 1, 2, 3`) stays superlinear or bends to $O(1)$ (`\Theta(1/k)` convergence to $\vartheta(H_9)$).

---

## 2. Mechanism `T1-2` — Coupled Fixed-Diagonal Neighborhood Schrijver Localizer (`\Psi_loc` & `\vartheta'_cpl`) — Exact `X_0^{\otimes d}` Refutation in `core_NPA2`

- **Scope tag:** `Unrestricted Theta(C_7) < vartheta` (via Seam `S2` / asymptotic `core_NPA2`, **with exact calibration across `G_27`, `Q_H`, `H_8`, `H_9`, `C_5^2 G1`**; note the single-copy fixed-Lovász-row slice `\Psi_loc` is a *necessary feasibility witness* for `X_0^{\otimes d}` in `core_NPA2`, NOT by itself a submultiplicative global bound!).
- **Broken closed bucket(s) & hidden assumption:** Escapes **Bucket 16** (not a submodular dimension rank), **Bucket 38** (not a cone sandwich $CP_n \subseteq K_n \subseteq \mathcal{S}_+^n$ or $\mathcal{S}_+^n \subseteq K_n$), and **Bucket 39** (not a finite positive-map cone $\mathcal{S}_+^n + \sum(\mathrm{id}\otimes\Phi_j^*)(\mathcal{S}_+^n)$) by coupling two **non-conic** objects inside `core_NPA2` (Bucket 49 / Move 2): the global Schrijver primal $M_a(k) = \operatorname{diag}(q) + (k-1)P \succeq 0$ and the **vertex-conditioned** neighborhood Schrijver localizers $G_1^{(u)}(k) = \operatorname{diag}_{v\in\overline{N}(u)}(p_{uv}) + (k-2)T^{(u)} \succeq 0$, locked together by the **same** marginal distribution $r_u(v) = p_{uv}/q_u$.

### 2.1 Exact Equations & Two Proven Structural Theorems

Inspecting Move 27B's `solve_core_npa2_general` (`M_a + G_1^{(u)} + lam_sum + lam_row`, matching Move 2 `exp206`) reveals two exact, previously unrecorded inequalities for **every** graph $G$:

1. **Dual-role normalization:** Let $(q, P, T) \ge 0$ be feasible for `core_NPA2(G; k)` ($\sum_u q_u = k$, $\sum_{v\in\overline{N}(u)} p_{uv} = q_u$, $\sum_{w\in\overline{N}(u)\cap\overline{N}(v)} t_{uvw} = p_{uv}$). Then:
   - $M_a(k) / k$ is a valid **Schrijver primal of $G$** with objective $\langle J, M_a(k)/k \rangle = \frac{1}{k}(k + (k-1)k) = k \le \vartheta'(G)$.
   - For every $u$ with $q_u > 0$, $G_1^{(u)}(k) / q_u$ is a valid **Schrijver primal of $G[\overline{N}(u)]$** with objective $\langle J, G_1^{(u)}(k)/q_u \rangle = 1 + (k-2) = k - 1 \le \vartheta'(G[\overline{N}(u)])$.
   - Defining the normalized row distribution $r_u(v) := p_{uv}/q_u$ on $\overline{N}(u)$ and the **exact fixed-diagonal Lovász/Schrijver functional**
     $$\vartheta(H; r) := \max_{\substack{W \succeq 0,\ W|_E = 0 \\ \operatorname{diag}(W) = r}} \langle J, W \rangle = \min_{\substack{d \in \mathbb{R}^{|V|},\ T|_{E^c}=0 \\ \operatorname{diag}(d) - J - T \succeq 0}} \langle r, d \rangle$$
     (and $\vartheta'(H; r)$ adding $W \ge 0$), `core_NPA2(G; k)` imposes the **exact coupled inequality**:
     $$k \;\le\; 1 + \min_{u:\, q_u > 0} \vartheta'\!\big(G[\overline{N}(u)];\, r_u\big) \;\le\; 1 + \max_u \vartheta'\!\big(G[\overline{N}(u)]\big).$$

2. **Exact $\boxtimes$-Multiplicativity of $\vartheta(G; r)$ (`Proposition T1-2a`):** For any graphs $G_1, G_2$ and distributions $r_1, r_2$, restricting to $\operatorname{supp}(r_1) \times \operatorname{supp}(r_2)$,
   $$\vartheta(G_1 \boxtimes G_2;\, r_1 \otimes r_2) = \vartheta(G_1; r_1)\,\vartheta(G_2; r_2).$$
   *Proof.* Primal: $W_1 \otimes W_2$. Dual: if $B_i = D_i - J_i - T_i \succeq 0$ on $\operatorname{supp}(r_i)$, then $(B_1+J_1)\otimes(B_2+J_2) - J_{12} = (D_1 - T_1)\otimes(D_2 - T_2) - J_{12}$ has diagonal $d_1 \otimes d_2 - 1$, equals $-1$ on $\overline{E}(G_1\boxtimes G_2)$, and exceeds $J_{12}$ by $B_1\otimes B_2 + B_1\otimes J_2 + J_1\otimes B_2 \succeq 0$, with dual objective $\langle r_1 \otimes r_2, d_1 \otimes d_2 \rangle = \vartheta(G_1; r_1)\vartheta(G_2; r_2)$. $\square$

3. **Theorem T1-2b (Exact All-$d$ Exclusion of $X_0^{\otimes d}$ from `core_NPA2(C_7^d)`):** Let $X_0$ be the optimal Lovász primal of $C_7$, and $r_7 := X_0[0,\cdot] / \sum_v X_0[0,v] = (0.301417, 0, 0.241717, 0.107574, 0.107574, 0.241717, 0)$ (zero on $\{1,6\}$!). For **every** $d \ge 1$, the exact normalized $0$-row $r_d^\circ := \frac{\vartheta^d r_7^{\otimes d} - \delta_0}{\vartheta^d - 1}$ on $C_7^{\boxtimes d}[\overline{N}(0)]$ obeys:
   $$\Psi_{\mathrm{loc}}(C_7^{\boxtimes d}; X_0^{\otimes d}) := 1 + \vartheta'\!\big(C_7^{\boxtimes d}[\overline{N}(0)];\, r_d^\circ\big) \;\le\; 1 + \frac{\vartheta(C_7)^d}{\vartheta(C_7)^d - 1}\,\vartheta(C_7; r_7)^d,$$
   where **$\vartheta(C_7; r_7) = 2.996472868$** (verified primal = dual to `1e-10`, AND $\vartheta(C_7^{\boxtimes 2}; r_7^{\otimes 2}) = 8.978849651 = 2.996472868^2$ to `1.65e-9`!). Hence $X_0^{\otimes d}$ is **strictly infeasible** in `core_NPA2(C_7^d)` for all $d \ge 1$ at rate `2.996473 << 3.258840 < 3.317667`!

### 2.2 Live-Verified Calibration Table (Local Mac, `CLARABEL`)

| Graph | $n$ | $\vartheta(G)$ | `1 + min/max vt'(G[Nbar(u)])` | `1 + min/max vt(G[Nbar(u)])` | `core_NPA2` | $\vartheta(G; r_u)$ (`min / max`) |
|---|---:|---:|---:|---:|---:|---:|
| **`C_5`** | `5` | `2.236068` | `2.000000 / 2.000000` | `2.000000 / 2.000000` | `2.0` | `1.994412` |
| **`C_5^2` (`G1`)** | `25` | `5.000000` | **`5.000000 / 5.000000`** | `5.000000 / 5.000000` | **`5.0`** | **`5.000000`** (at $r_{G_1}$) |
| **`C_7`** | `7` | `3.317667` | `3.000000 / 3.000000` | `3.000000 / 3.000000` | `3.0` | **`2.996473`** (`gap = +0.3212`) |
| **`C_7^2`** | `49` | `11.006916` | **`10.633271 / 10.633271`** | `10.747682 / 10.747682` | **`10.302820`** | `8.978850` ($r_7^{\otimes 2}$; `Nbar(0)`: `7.989159`) |
| **`C_7_bar`** | `7` | `2.109916` | — | — | `2.0` | `1.998642` (non-mult slice!) |
| **`G_27`** | `27` | `9.000000` | **`7.000000 / 7.000000`** | `7.000000 / 7.000000` | **`7.000155`** | `6.984045` (`gap = +2.0160`) |
| **`H_8`** | `8` | `3.301694` | `3.000000 / 3.000000` | `3.000000 / 3.000000` | `3.0` | `2.987971 / 2.996691` |
| **`H_9`** | `9` | `3.313539` | `3.000000 / 3.000000` | `3.000000 / 3.000000` | `3.0` | `2.924042 / 2.996552` |
| **`P29_12`** | `12` | `3.306352` | `3.000000 / 3.000000` | `3.000000 / 3.000000` | — | `2.717823 / 2.996700` |
| **`P37_12`** | `12` | `3.308519` | `2.000000 / 3.000000` | `2.000000 / 3.000000` | — | `2.397838 / 2.996648` |
| **`H_12`** | `12` | `3.314723` | `3.000000 / 3.000000` | `3.000000 / 3.000000` | — | `2.903938 / 2.996532` |

- **Why `C_7^2` drops a full `0.33045` below `1 + vt'(C_7^2[Nbar(0)])`:** `1 + vt'(C_7^2[Nbar(0)]) = 10.633271 < 10.747682 = 1 + vt(C_7^2[Nbar(0)]) < 11.006916`, while `core_NPA2(C_7^2) = 10.302820` — purely because `r_u` must *simultaneously* sit inside the $M_a$-feasible cone $\langle J, M_a/k \rangle = k$ **and** sustain $k - 1 \le \vartheta'(G[\overline{N}(u)]; r_u)$!
- **Crucial honesty note on `W32.3`:** The *single-row* slice $\vartheta(G; r_0)$ is **not** globally $\boxtimes$-submultiplicative over $G \in \mathcal{G}$ (giving $2.996473 \times 1.998642 = 5.9889 < 7$ on $(C_7, \overline{C_7})$), and `core_NPA2` itself is supermultiplicative (`3.0 -> 3.2098 -> 3.2881` on $C_7^{1,2,3}$). Only the **asymptotic** coupled limit $\Theta_{\mathrm{cpl}}(G) := \lim_{d\to\infty} \mathrm{core\_NPA2}(G^{\boxtimes d})^{1/d}$ obeys $\Theta_{\mathrm{cpl}}(C_7)\Theta_{\mathrm{cpl}}(\overline{C_7}) \ge 7$ (by Sandwich with $\Theta(G)$).

### 2.3 The Open Asymptotic Question & Sharpest Falsifier (`T1-2`)

In `C_7^d`, unlike $X_0^{\otimes d}$ (which has $r_1 = r_6 = 0$ on every coordinate and is killed by Theorem T1-2b at `2.996473`), a **non-product** feasible `core_NPA2(C_7^d)` row $r^{(d)} \in \Delta(\overline{N}(0))$ is allowed to have nonzero coordinate marginals on $\{1, 6\}$ (just as `G1` on `C_5^2` puts mass `1/5` on coord values `1, 4`!). Therefore define the **variational coupled-marginal upper bound** on $\Theta_{\mathrm{cpl}}(C_7)$:
$$\mathcal{V}_d(C_7) := \max_{\substack{r \in \Delta(\overline{N}(0))^{B_d} \\ M_a(k) \succeq 0,\ \operatorname{row}_0(M_a) = r}} \min\!\Big\{\, \frac{1}{r_0},\;\; 1 + \vartheta'\!\big(C_7^{\boxtimes d}[\overline{N}(0)];\, r^\circ\big) \,\Big\} \qquad \big(\ge \mathrm{core\_NPA2}(C_7^{\boxtimes d})\big).$$

- **Sharpest weakest-lemma falsifier (`< 10 s` local Mac, single-threaded):** On `C_7^d` ($d = 1, 2, 3$), test the **coordinate-marginal entropy / support relaxation**: maximize $\vartheta(C_7; \bar{r})$ over all symmetric single-coordinate marginals $\bar{r} = (r_0, r_1, r_2, r_3, r_3, r_2, r_1)$ arising from a valid **`M_a`-feasible** symmetric distribution $r^{(d)}$ on $C_7^{\boxtimes d}$ (where $M_a = \operatorname{diag}(1) + (k-1) P \succeq 0$, $P_{0,v} = r^{(d)}_v$, $\sum_v r^{(d)}_v = 1$, AND **every** $v \in N(0) = \{0,1,6\}^d \setminus \{0\}$ has $r^{(d)}_v = 0$).
  - **Refutation criterion for `T1-2`:** If the optimal `M_a`-feasible row $r^{(d)}$ achieves $\vartheta(C_7^{\boxtimes d}; r^{(d)})^{1/d} \to \vartheta(C_7)$ as $d \to \infty$ (via a convex mixture of $X_0^{\otimes d}$ with tiny mass on $\{1,6\}$ so $M_a$ stays feasible at $k = \vartheta^d(1 - o(1))$ while lifting $\vartheta(C_7; \bar{r})$ from `2.996473` up to `3.317667`!), then `core_NPA2`'s `0.33045` drop at $d = 2$ is strictly a finite-$d$ $1/d$ boundary effect and **Seam `S2` collapses to $\vartheta(C_7)$**. Conversely, if the constraint $k - 1 \le \vartheta'(C_7^{\boxtimes d}[\overline{N}(0)]; r^\circ)$ stays bounded strictly below $(1-c)\vartheta(C_7)^d$ for ALL $M_a$-feasible $r^{(d)}$ (even with $r_1 = r_6 > 0$ — test directly on $d = 2, 3$!), it yields an exact all-$d$ upper-bound proof mechanism for $\Theta_{\mathrm{qc}}(C_7) < \vartheta(C_7)$ and **immediately** tests `Q_H` ($\Theta(Q_H) < \vartheta(Q_H)$? Remember one-way only!).
- **Future `wick` 32-core plan (`CUDA_VISIBLE_DEVICES=""`):**
  1. Run exact `B_d`-orbit + `uint8 Z/256Z` bitshift LUTs + **pure-FFT** circulant $M_a$ eigenvalue evaluation on $C_7^{\boxtimes 3}$ (`343` verts, `B_3` ~`30` orbits) and $C_7^{\boxtimes 4}$ (`2,401` verts, `B_4` orbits) to compute $\mathcal{V}_3(C_7)^{1/3}$ and $\mathcal{V}_4(C_7)^{1/4}$ (comparing directly against `core_NPA2(C_7^3) = 35.549779`, `cbrt = 3.288105`, and checking `1 + vt'(C_7^3[Nbar(0)])^{1/3}`!).
  2. Run the exact `core_NPA2` coupled check on `Q_H^2` (`49^2 = 2,401` verts, `GL(2,7)`-reduced via 32-core sparse assembly) vs `H_9^2` (`10.235154`) and `P29_12^2`, `P37_12^2` to test whether $\alpha_{\mathrm{qc}}^{(2)}$ beats $1 + \vartheta'(Q_H^2[\overline{N}(0)])$ as cleanly as on $C_7^2$ (`0.33045` drop).

---

## 3. Mandatory Prior-Art Audit Summary

- `atlas_query.py --open-seams` and `--bucket {16, 38, 39, 43, 49}` verified exact escape conditions.
- `atlas_query.py --search` / `archive_search.py` run on:
  - `schrijver asymptotic tensor power cone nonnegative PSD` (`0` atlas hits) / `vartheta prime asymptotic limit H_9 H_8 DNN copositive` (`8` hits: Move 26–30 context; no collapse proof of `Thm 30B-1`).
  - `hyperbolic Lorentzian determinantal Schatten banach gamma_2 haagerup` (`0` atlas hits) / `Banach gamma_p ell_p Schatten hyperbolic Lorentzian` (`8` hits: diagonal-sign-invariant norms sealed by `Step 18 Thm 2A-2` — avoided!).
  - `Haagerup completely bounded Schur multiplier operator system` (`8` hits: sealed by `gen23 Thm S76(c)` — avoided!).
  - `Krivine Handelman Polya copositive simplex` / `Perron Frobenius Sinkhorn tropical` / `Voiculescu free probability` / `Krein indefinite` / `realignment CCNR PPT` / `free spectrahedron` / `Petz Renyi log-det Bregman` / `projective rank` (all audited; known seals avoided!).
  - `signless Laplacian beta_crit parity dual` (`0` atlas hits) / `signless Laplacian Schrijver parity odd-F` (no prior `tau_1 = vt` barrier proof).
  - `neighborhood Schrijver localizer 1 + vartheta` (no prior fixed-diagonal `vartheta(C_7; r_7)^d = 2.996473^d` proof excluding $X_0^{\otimes d}$ from `core_NPA2`!).

---

## 4. Recommended Convocation 7 Action Priority (Chair T1)

1. **Immediate (`< 10 s` local):** Run the two falsifiers: (a) $\beta_{\mathrm{eff}}(H_9^{\boxtimes 2}; F_1)$ + exact `vt(H_9^2 + single-F_1)` vs `vt(H_9^2 + odd-F_1)`; (b) the $d = 2, 3$ `M_a`-feasible marginal relaxation $\max_{r \in \mathcal{F}(M_a)} \vartheta(C_7^{\boxtimes d}; r^\circ)^{1/d}$ to test whether `T1-2` survives once $r_1 = r_6 > 0$ is permitted (with `C_5^2 G1` as positive control).
2. **Next `wick` 32-core run:** **`C_7^4` `V_4(C_7)`** (using pure-FFT circulant $M_a$ + `uint8 Z/256Z` orbits) paired with **`H_9^4` `vt'` vs `vt(H_9^4 + odd-F_1)`** to resolve both Paradox 2 and the Seam `S2` scaling trend simultaneously.

# Team `Beta-F1c-Constructive-Generator` — Chunk 15 Report

**Program:** Dual-Frontier First-Principles Program for $\Theta(C_7)$ (`chunk15/beta_f1c_generator/`, purely asymptotic pivot)  
**Reproducibility:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py`  
**Runtime:** `127.09 s`, exit `0`, **zero warnings under `-W error`** (`-m py_compile` clean, `--verify-only` passed without overwriting `results.json`)  
**Deliverables:** [script.py](script.py) · [results.json](results.json) (`100,122` bytes, strict RFC 8259 JSON, `allow_nan=False`, zero compiled binaries, zero `__pycache__`, zero `* 2.*` files, zero arbitrary `time_limit` caps on exact `HiGHS` MILPs) · [REPORT.md](REPORT.md)  
**Constants:** $\Theta_{\mathrm{LB}}(C_{23}) = 3.2588407547$, $r_0 = 1/\Theta_{\mathrm{LB}} = 0.30685758380295836$ *(prompt rounded: `0.3068575818`, diff `2.0e-9`, all margins `> 1e-4`)*, $\vartheta(C_7) = 3.3176672074$, $1/\vartheta(C_7) = 0.3014166086$, $\vartheta(\overline{C_7}) = 2.1099162642$, $\vartheta(H_8) = 3.3016943763$, $1/\vartheta(H_8) = 0.3028747959$, $\vartheta(H_1) = 2.0641777725$, $\vartheta(\overline{H_1}) = 4.3600895814$, $\alpha(K_1) = \Theta(K_1) = \vartheta(K_1) = 9.0$.  
**Gate 1 checks:** $\vartheta(\overline{K_2}) = 2.00000000$, $\vartheta(\overline{K_3}) = 3.00000000$.  
**Total 9-chain verified (`8/8` explicit co-homomorphism witnesses):** $K_2 < H_1 < \overline{C_7} < C_5 < P_6 < H_8 < C_7 < \overline{H_1} < K_1$.

---

## Executive Summary

| Component | Verdict | Headline Certified Result |
|---|---|---|
| **Part A — Exact Asymptotic Polar $D_\infty(G)$ & Vrana Axioms** | **`PROVED` + `MISSING_AXIOM_ISOLATED`** | $D_\infty(G) := \{y\in\mathbb{R}_+^V : r_0^k m_G(I)^\top y \le 1\ \forall k\ge 0, I\in\mathrm{IS}(C_7^k\boxtimes G)\}$ satisfies **all** Vrana axioms (anti-blocking, soundness, $e_v\in D_\infty \Leftrightarrow r_0\le 1/\Theta(C_7)$, co-homomorphism pullback, disjoint-union gauge additivity, $r_0\mathbf{1}_7\in D_\infty(C_7) \Leftrightarrow r_0\le 1/\Theta(C_7)$, $r_0\mathbf{1}_7\otimes D_\infty(G)\subseteq D_\infty(C_7\boxtimes G)$) **except tensor-product closure $D_\infty(G)\otimes D_\infty(H)\subseteq D_\infty(G\boxtimes H)$**. Proved **unconditionally for ALL $r_0 \in (0, 1/\vartheta(C_7))$** that $D_\infty(C_5)^{\otimes 2}\not\subseteq\mathrm{STAB}^\circ(C_5^2)$ (hence **$D_{\mathrm{cl}} \subsetneq D_\infty$ strictly**!). At `F1c`'s $r_0$, both finite truncations $D_1, D_2$ violate $\mathrm{STAB}^\circ$ on **`13/28`** unordered pairs (incl. `C_5^2: 1.0660`, `H_1⊠H̄_1: 1.0861`, `C_7⊠C̄_7: 1.0488`, `C_7^2: 1.0357`, `H_8^2: 1.0357`). |
| **Part B, Gen. 1 — `TH(Ḡ)`-plus-ray $D(G)=\operatorname{conv}(c(G)\mathrm{TH}(\overline{G})\cup\operatorname{down}(r(G)\mathbf{1}_V))$** | **`EXACT_DICHOTOMY`** (No-Go under $e_v\in D$) | Under $e_v\in D(G)$ (or $c(\overline{C_7})=1$, or monotone $c$ with $c(K_1)=1$): **`INFEASIBLE`** (`HiGHS Status 8`, exact 3-line proof: $B_{\overline{C_7}, C_7}=\vartheta(C_7)\implies r(C_7)\le 1/\vartheta(C_7)$). Dropping $e_v\in D(G)$ yields an LP-feasible region over all `9×9` pairs with exact optimal **`max_min_c = 1/(r_0\vartheta(C_7)) = 0.982269`** (`phi_D(C_7)=3.258841`, `phi_D(C̄_7)=2.148003`, `phi_D(K_1)=9.0`, `max_resid = 5.8e-10`), linearly interpolating $\max\min c = \phi(C_7)/\vartheta(C_7)$, **but** loses $e_v$ and fails strict closure $D(G)\otimes D(H)\subseteq D(G\boxtimes H)$. |
| **Part B, Gen. 2 — $p$-norm-shrunk $D_p(G)=\operatorname{conv}(T_p(G;t_p(G))\cup\operatorname{down}(r(G)\mathbf{1}_V))$** | **`REFUTED`** (All 3 Specs + Universal Closure Obstruction) | **(Spec A, $t_p=\vartheta$):** fails $C_7\boxtimes\overline{C_7}$ for $p\ge 4/3$ (`1.0181 > 1`) and breaks $\phi\le\bar\chi_f$ on $\overline{C_7}$ at $p=1$ (`3.3177`). **(Spec B, $t_p=n^{1/p}/\phi$, exact multiplicativity):** killed by `I_8` on $C_7\boxtimes K_1$ for all $p \le p_{\mathrm{crit}} = \mathbf{1.7087}$ (`p=1, 4/3, 3/2` fail `1.0181 > 1`), and loses $e_v$ on $\overline{K_m}$ for **all $p > 1$** (and on $C_7, \overline{H_1}, H_8$ for $p\ge 2$). **(Spec C, $t_p=1$):** passes weak $\mathrm{STAB}^\circ$ on our 49-pair witness screen for $p\le 2$ (fails `p=3, 4, ∞` at `1.0181`), **but** breaks $\mathrm{STAB}(\overline{G})\subseteq D_p(G)$ ($2^{1/p}>1$). **Universal No-Go (ALL $p\in[1,\infty]$):** $r_0\mathbf{1}_7\otimes e_0 \notin \operatorname{conv}(\mathrm{TH}(\overline{C_7\boxtimes\overline{C_7}})\cup\operatorname{down}(\frac{1}{7}\mathbf{1}_{49}))$ via $(1/\vartheta(C_7))\mathbf{1}_7\otimes e_0$ (**`1.018051 > 1.0`**). |
| **Part B, Gen. 3 — Quantitative Separation & Closure Obstruction for `F1c`** | **`PROVED`** (Exact Geometry) | Any `F1c` corner ($r_0=0.306858$) must **simultaneously** protrude outside $\mathrm{TH}(\overline{C_7})$ (gauge **`1.018051`**, `dist_2 = 0.014396`, `17.05%` into the `TH→QSTAB` gap) and $\mathrm{TH}(\overline{H_8})$ (gauge **`1.013150`**, `dist_2 = 0.010953`), **while** retracting inside $\mathrm{TH}(C_7)$ (`c_in(C̄_7) ≤ 0.982269`, `dist_2 = 0.022234`) and $\mathrm{TH}(\overline{K_1})$ (`I_8` cuts off $y_t$, `c_in(K_1) ≤ 0.994588`). Hence no $c\cdot\mathrm{TH}(\overline{G})$ (`c_out(C_7)^2 = 1.036429 > 1`), no $\mathrm{TH}(\overline{G})\cap H$, and no $T_p+\text{ray}$ under strict closure can generate `F1c`. |

---

## 1. Part A — Exact Asymptotic Polar $D_\infty(G)$ & Vrana Axioms

Define:
$$D_\infty(G) := \bigl\{ y \in \mathbb{R}_+^{V(G)} : r_0^k \, m_G(I)^\top y \le 1 \ \forall k \ge 0,\ \forall I \in \mathrm{IS}(C_7^k \boxtimes G) \bigr\}, \qquad D_\infty^{\mathrm{TH}}(G) := D_\infty(G) \cap \mathrm{TH}(\overline{G}).$$

### 1.1 Exact Vrana Axiom Audit

| Axiom | $D_\infty(G)$ | $D_\infty^{\mathrm{TH}}(G)$ | Exact Proof / Quantifier |
|---|---|---|---|
| Closed convex anti-blocking in $\mathbb{R}_+^V$ | **`YES`** (all $r_0\ge 0$) | **`YES`** (all $r_0\ge 0$) | Intersection of half-spaces with normals $r_0^k m_G(I)\ge 0$. |
| Soundness $D(G)\subseteq\mathrm{STAB}^\circ(G)$ | **`YES`** (all $r_0\ge 0$) | **`YES`** (all $r_0\ge 0$) | $k=0$ enforces $\mathbf{1}_I^\top y \le 1$ $\forall I\in\mathrm{IS}(G)$ (so $\phi_D \ge \alpha$). |
| Vertex containment $e_v \in D(G)$ | **IFF $r_0 \le 1/\Theta(C_7)$** | **IFF $r_0 \le 1/\Theta(C_7)$** | $\max_I m_G(I)_v = \alpha(C_7^k)$, so $\sup_{k\ge 0} r_0^k \alpha(C_7^k)\le 1 \Leftrightarrow r_0 \le 1/\Theta(C_7)$. |
| Co-homomorphism $G\le H$ ($f:\overline{G}\to\overline{H}$) | **`YES`** (all $r_0\ge 0$) | **`YES`** (all $r_0\ge 0$) | $\mathrm{id}_{C_7^k}\times f$ maps $I\in\mathrm{IS}(C_7^k\boxtimes G)$ injectively to $J\in\mathrm{IS}(C_7^k\boxtimes H)$ with $m_G(I)^\top f^*(y) = m_H(J)^\top y$. |
| Disjoint-union additivity $D(G\sqcup H)$ | **`YES`** (all $r_0\ge 0$) | **`YES`** (all $r_0\ge 0$) | $\|(y,z)\|_{D_\infty(G\sqcup H)} = \|y\|_{D_\infty(G)} + \|z\|_{D_\infty(H)}$ $\implies$ $\operatorname{conv}((D_\infty(G)\times 0)\cup(0\times D_\infty(H)))$. |
| `F1c` seed $r_0\mathbf{1}_7 \in D(C_7)$ | **IFF $r_0 \le 1/\Theta(C_7)$** | **IFF $r_0 \le 1/\vartheta(C_7)$** (*fails F1c!*) | $r_0^k m_{C_7}(I)^\top(r_0\mathbf{1}_7) = r_0^{k+1}|I| \le 1$ $\forall k\ge 0 \Leftrightarrow r_0 \le 1/\Theta(C_7)$; $r_0\mathbf{1}_7\notin\mathrm{TH}(\overline{C_7})$ (`1.018051 > 1`). |
| $r_0\mathbf{1}_7\otimes D(G)\subseteq D(C_7\boxtimes G)$ | **`YES`** (all $r_0\ge 0$) | **IFF $r_0 \le 1/\vartheta(C_7)$** | Level shift $k\mapsto k+1$: $r_0^k m_{C_7\boxtimes G}(I)^\top(r_0\mathbf{1}_7\otimes y) = r_0^{k+1} m_G(I)^\top y \le 1$. |
| 1-vert $K_1^{(1)}$: $D(K_1^{(1)})=[0,1]$ | **IFF $r_0 \le 1/\Theta(C_7)$** | **IFF $r_0 \le 1/\Theta(C_7)$** | $\sup_{k\ge 0} r_0^k\alpha(C_7^k) = 1$ if $r_0\le 1/\Theta(C_7)$, else $+\infty$ (collapsing to $\{0\}$). |
| **81-vert $K_1$: $\frac{1}{9}\mathbf{1}_{81}\in D(K_1)$** | **IFF $\forall k\ge 0,\ \alpha(C_7^k\boxtimes K_1)\le 9r_0^{-k}$** | Same ($\frac{1}{9}\mathbf{1}_{81}\in\mathrm{TH}(\overline{K_1})$) | ($\Rightarrow$): $\alpha(C_7^k\boxtimes K_1)\ge 9\alpha(C_7^k)\implies r_0\le 1/\Theta(C_7)$. ($\Leftarrow$): automatic for $r_0\le 1/\vartheta(C_7)$ (or if $\exists\phi\in\Delta(\mathcal{G})$ with $\phi(C_7)\le 1/r_0$ and $\phi(K_1)=9$); otherwise **strictly stronger** than $r_0\le 1/\Theta(C_7)$ alone. |
| **Tensor closure $D(G)\otimes D(H)\subseteq D(G\boxtimes H)$** | **`NO` (missing axiom!)** | **`YES`** iff $r_0\le 1/\vartheta(C_7)$ (where $D_\infty^{\mathrm{TH}}=\mathrm{TH}$) | Fails unconditionally for all $r_0\in(0, 1/\vartheta(C_7))$ via $C_5^2$ (Theorem below). |

*(Note: For $K_1$ at `F1c`'s $r_0$, $k=0\Rightarrow 9$, $k=1\Rightarrow 27$, $k=2\Rightarrow [90,94] < 95.5804$, $k=3\Rightarrow [297, 328]$ vs $311.4813$.)*

### 1.2 Exact Proof That $D_{\mathrm{cl}} \subsetneq D_\infty$ Strictly
- **Theorem (Unconditional for ALL $r_0 \in (0, 1/\vartheta(C_7))$):** Since $r_0\vartheta(C_7) < 1$, for $k=0$ we have $\alpha(C_5)=2<\sqrt{5}$, and for all $k\ge 1$, $r_0^k\alpha(C_7^k\boxtimes C_5) \le r_0^k\vartheta(C_7)^k\sqrt{5} \le \sqrt{5}\,r_0\vartheta(C_7) < \sqrt{5}$. Setting $t^* := 1/\max(2, \sqrt{5}\,r_0\vartheta(C_7)) > 1/\sqrt{5}$, we have $t^*\mathbf{1}_5 \in D_\infty(C_5)$, yet $(t^*\mathbf{1}_5)^{\otimes 2}\notin\mathrm{STAB}^\circ(C_5^2)$ because $5(t^*)^2 > 1$:
  - $r_0 = 0.3000$: $r_0\vartheta(C_7) = 0.995300$, $t^* = 0.449325 > 0.447214$, **$5(t^*)^2 = 1.009466 > 1$**.
  - $r_0 = 0.3010$: $r_0\vartheta(C_7) = 0.998618$, $t^* = 0.447833 > 0.447214$, **$5(t^*)^2 = 1.002770 > 1$**.
  - $r_0 = 0.3014$: $r_0\vartheta(C_7) = 0.999945$, $t^* = 0.447238 > 0.447214$, **$5(t^*)^2 = 1.000110 > 1$**.
  Hence whenever $D_{\mathrm{cl}}$ is sound ($D_{\mathrm{cl}}\subseteq\mathrm{STAB}^\circ$, hence $D_{\mathrm{cl}}\subseteq D_\infty$), **$D_{\mathrm{cl}}(C_5)\subsetneq D_\infty(C_5)$ strictly**.
- **Finite-level $D_1, D_2$ at `F1c`'s $r_0 = 0.306858$:** Across `S_7 = {C_7, C̄_7, C_5, H_1, H̄_1, H_8, K_1}`:

| Graph | $\alpha_0$ | $\alpha(C_7\boxtimes G)$ | $\alpha(C_7^2\boxtimes G)$ | $u_{\max}(D_1)$ | $u_{\max}(D_2)$ | $\phi_{D_1}(G)$ |
|---|---:|---:|---:|---:|---:|---:|
| `C_7` | `3` | `10` | `33` | `0.325884` | `0.321819` | `3.068576` |
| `C̄_7` | `2` | `7` | `22` | `0.465549` | `0.465549` | `2.148003` |
| `C_5` | `2` | `7` | `23` | `0.465549` | `0.461741` | `2.148003` |
| `H_1` | `2` | `6` | `21` | `0.500000` | `0.500000` | `2.000000` |
| `H̄_1` | `4` | `13` | `44` | `0.250000` | `0.241365` | `4.000000` |
| `H_8` | `3` | `10` | `33` | `0.325884` | `0.321819` | `3.068576` |
| `K_1` | `9` | `27` | `[90, 94]` | `0.111111` | `0.111111` | `9.000000` |

  Both $D_1$ and $D_2$ violate $\mathrm{STAB}^\circ(G\boxtimes H)$ on **`13/28`** unordered pairs (top $D_2$ excesses: `H_1⊠H̄_1: 1.086141`, `C_5^2: 1.066024`, `C_7⊠C̄_7: 1.048758`, `H̄_1^2: 1.048624`, `C_7⊠C_5: 1.040181`, `C_5⊠H_8: 1.040181`, `C_7^2: 1.035678`, `H_8^2: 1.035678`, `C_7⊠H_8: 1.035678`). Therefore $D_\infty$ is **not** automatically $\otimes$-closed — an explicit closure operator $D_{\mathrm{cl}}$ is strictly required.

---

## 2. Part B — Three Explicit Computable Generators

### 2.1 Generator 1 — `TH(Ḡ)`-plus-ray: $D(G) = \operatorname{conv}(c(G)\mathrm{TH}(\overline{G})\cup\operatorname{down}(r(G)\mathbf{1}_V))$

On the total 9-chain $S_9 = [K_2, H_1, \overline{C_7}, C_5, P_6, H_8, C_7, \overline{H_1}, K_1]$, $D(G)\otimes D(H)\subseteq\mathrm{STAB}^\circ(G\boxtimes H)$ reduces **exactly** to the log-linear system over all `81` ordered pairs:
$$c(G)c(H) \le 1, \qquad c(G)r(H)B_{G,H} \le 1, \qquad r(G)r(H)\alpha(G\boxtimes H) \le 1,$$
where $B_{G,H} := \max_{I\in\mathrm{IS}(G\boxtimes H)} h_{\mathrm{TH}(\overline{G})}(m_G(I))$. *(Exact theorems proved: $B_{K_2,H} = B_{P_6,H} = \alpha(H)$ — since maximal cliques of bipartite $P_6$ are edges `{i,i+1}`, **not** size-3 independent sets! — $B_{K_1, K_2}=1$, $B_{K_1,K_1}=9$, and $B_{\overline{C_7}, C_7} = \vartheta(C_7) = 3.317667$, $B_{C_7, \overline{C_7}} = \vartheta(\overline{C_7}) = 2.109916$, $B_{H_1, \overline{H_1}} = \vartheta(C_9) = 4.360090$, $B_{\overline{H_1}, H_1} = \vartheta(\overline{C_9}) = 2.064178$.)*

| Axiom Set | Constraints Added | Feasible at $r(C_7)\ge r_0$? | Exact Result |
|---|---|---|---|
| **I** | $e_v \in D(G)$ ($\implies c(G)=1\ \forall G$) | **`NO`** (`HiGHS Status 8`) | $\max r(C_7) = 0.301417 = 1/\vartheta(C_7)$ (`1/r = 3.317667`). |
| **IIa** | Monotone $c, r$ + $c(K_1)=1$ | **`NO`** (`HiGHS Status 8`) | Monotonicity forces $c(G)=1\ \forall G\implies$ reduces to I. |
| **IIIa** | Drop $e_v$, keep $c(\overline{C_7})=1$ | **`NO`** (both $K_1$ branches) | $c(\overline{C_7})\cdot r(C_7)\cdot\vartheta(C_7)\le 1$ kills $r(C_7)\ge r_0$ immediately. |
| **IIb** | Monotone $c, r$ + $r(K_1)=1/9$ + free $c\le 1$ | **`YES`** (`resid = 5.8e-10`) | Exact $\max\min c = \mathbf{0.982269} = 1/(r_0\vartheta(C_7))$. |
| **IIIb** | Free $c\le 1$, $r\le c$, $\phi_D(K_1)=9$ | **`YES`** (`resid = 0.0`) | Exact $\max c(\overline{C_7}) = \mathbf{0.982269}$; with conservative $B_{\mathrm{ub}}$: $\max\min c = 0.120698$. |

**Exact IIb Witness (`phi_D(C_7) = 3.258841`, `phi_D(K_1) = 9.0`):**
- `c`: `K_2=1.0, H_1=1.0, C̄_7=0.982269, C_5=0.982269, P_6=0.982269, H_8=0.982269, C_7=0.982269, H̄_1=0.982269, K_1=0.982269`
- `r`: `K_2=1.0, H_1..C_7=0.306858, H̄_1=0.111111, K_1=0.111111`
- `phi_D`: `K_2=1.0, H_1=2.064178, C̄_7=2.148003, C_5=2.276432, P_6=3.054154, H_8=3.258841, C_7=3.258841, H̄_1=4.438795, K_1=9.0`
- **Sweep of $\max\min c$ vs. $\phi_D(C_7)$:** Exact linear law $\max\min c = \phi_D(C_7)/\vartheta(C_7)$ (`3.258841→0.982269`, `3.27→0.985632`, `3.29→0.991661`, `3.30→0.994675`, `3.31→0.997689`, `3.317667→1.000000`).
- **Obstruction:** Even IIb drops $e_v\in D(G)$ for all $G\ge \overline{C_7}$ and fails strict closure $D(G)\otimes D(H)\subseteq D(G\boxtimes H)$ (see Universal Separating Functional in §2.2 below).

*(Honesty note: $B_{G,H}$ for `K_1` pairs uses verified witness LBs and trivial $\alpha(G\boxtimes H)$ UBs; `IIIb (B_ub)` confirms feasibility even under those conservative UBs, while the exact impossibility in I/IIa/IIIa uses only the exact lower bound $B_{\overline{C_7}, C_7} = \vartheta(C_7)$.)*

### 2.2 Generator 2 — $p$-Norm-Shrunk Corner $D_p(G) = \operatorname{conv}(T_p(G; t_p(G))\cup\operatorname{down}(r(G)\mathbf{1}_V))$

Here $T_p(G; t) := \{y\in\mathrm{TH}(\overline{G}) : \|y\|_p\le t\}$. Since $\|y\otimes z\|_p = \|y\|_p\|z\|_p$ exactly, $T_p$ preserves multiplicative norm caps. Tested across `p ∈ {1, 4/3, 3/2, 2, 3, 4, ∞}` on all `7×7 = 49` pairs of `S_7 = [C_7, C̄_7, C_5, H_1, H̄_1, H_8, K_1]` (including Chunk 11's verified `0`-edge `I_8` witness and $y_t\in\mathrm{TH}(\overline{K_1})$ on $C_7\boxtimes K_1$):

| $p$ | `‖y_t‖_p` | `‖u_81‖_p` (Spec B) | Spec A ($t=\vartheta$): `r_0·B(C̄_7,C_7)` | Spec B ($t=n^{1/p}/\phi$): `max lhs` (`n_viol`) | Spec B `e_v` missing on $S_7$ (and $\overline{K_2}$?) | Spec C ($t=1$): `max lhs` (`n_viol`) | Spec D: `t_max(C̄_7)` (`≥1`?) |
|---|---:|---:|---:|---|---|---|---:|
| **`1`** | `3.2766` | `9.0000` | `0.9206` *($\phi_{\overline{C_7}}=3.318$)* | **`1.0181`** (`1`: `K_1×C_7` / `I_8`) | `[]` (`K̄_2: OK`) | `1.0000` (`0`) *($\phi_{\overline{C_7}}=7.00$)* | `3.2588` (`True`) |
| **`4/3`** | `2.0062` | `3.0000` | **`1.0181`** (fail) | **`1.0181`** (`1`: `K_1×C_7` / `I_8`) | `[]` (**`K̄_2: FAIL`**) | `1.0000` (`0`) *($\phi_{\overline{C_7}}=4.30$)* | `2.0035` (`True`) |
| **`3/2`** | `1.7048` | `2.0801` | **`1.0181`** (fail) | **`1.0181`** (`1`: `K_1×C_7` / `I_8`) | `['H̄_1']` (**`K̄_2: FAIL`**) | `1.0000` (`0`) *($\phi_{\overline{C_7}}=3.66$)* | `1.7036` (`True`) |
| **`2`** | `1.2319` | `1.0000` | **`1.0181`** (fail) | `1.0000` (`0`) | `['C_7','H̄_1','H_8']` (**`FAIL`**) | `1.0000` (`0`) *($\phi_{\overline{C_7}}=2.65$)* | `1.2317` (`True`) |
| **`3`** | `0.8906` | `0.4807` | **`1.0181`** (fail) | `1.0000` (`0`) | `6/7` (**`FAIL`**) | **`1.0181`** (`2`) | **`0.8906`** (`False`) |
| **`4`** | `0.7573` | `0.3333` | **`1.0181`** (fail) | `1.0000` (`0`) | `7/7` (**`FAIL`**) | **`1.0181`** (`2`) | **`0.7573`** (`False`) |
| **`∞`** | `0.4655` | `0.1111` | **`1.0181`** (fail) | `1.0000` (`0`) | `7/7` (**`FAIL`**) | **`1.0181`** (`2`) | **`0.4655`** (`False`) |

- **Exact `I_8` crossover in Spec B:** `||y_t||_p = ||u_81||_p` at **`p_crit = 1.708680`**. For `p ≤ 1.7087`, $y_t$ (and even $y_{\mathrm{emb}}$) survives inside $T_p(K_1; n^{1/p}/9)$ and defeats $r_0\mathbf{1}_7$. For `p ≥ 2`, $T_p$ cuts off $y_t$ on $K_1$, **but** simultaneously cuts off $e_v$ on $C_7, \overline{H_1}, H_8$ — and on $\overline{K_m}$ ($m\ge 2$) for **every $p > 1$** ($t_p(\overline{K_m}) = m^{1/p - 1} < 1$).
- **Spec C ($t_p = 1.0$):** Breaks $\mathrm{STAB}(\overline{G})\subseteq D_p(G)$ for every $p<\infty$ (`K_2` clique `1_2` has $\|1_2\|_p = 2^{1/p} > 1$) and for $p\ge 3$ fails `K_1×C_7` and `C̄_7×C_7` (`1.0181 > 1`).
- **Universal Strict-Closure Obstruction (ALL $p \in [1, \infty]$, and ALL $T_p\subseteq\mathrm{TH}$ + ray):** Consider the linear functional $w := \frac{1}{\vartheta(C_7)}\mathbf{1}_7\otimes e_0$ on $C_7\boxtimes\overline{C_7}$:
  - On $\mathrm{TH}(\overline{C_7\boxtimes\overline{C_7}})$: $\max w^\top y = \max_{y\in\mathrm{TH}(\overline{C_7})}\frac{1}{\vartheta(C_7)}\mathbf{1}_7^\top y = \mathbf{1.000000}$ (since fiber $0$ is an induced $C_7$).
  - On $\operatorname{down}(\frac{1}{7}\mathbf{1}_{49})$: $w^\top(\frac{1}{7}\mathbf{1}_{49}) = \frac{1}{\vartheta(C_7)} = \mathbf{0.301417} < 1$.
  - On $r_0\mathbf{1}_7\otimes e_0 \in D_p(C_7)\otimes D_p(\overline{C_7})$: $w^\top(r_0\mathbf{1}_7\otimes e_0) = r_0\vartheta(C_7) = \mathbf{1.018051} > 1.0$.
  Hence **$r_0\mathbf{1}_7\otimes e_0 \notin \operatorname{conv}(\mathrm{TH}(\overline{C_7\boxtimes\overline{C_7}})\cup\operatorname{down}(\frac{1}{7}\mathbf{1}_{49}))$** for **every** choice of $p$ or $c\le 1$.

### 2.3 Generator 3 — Exact Quantitative Separation Between $D_{\mathrm{F1c}}(G)$ and $\mathrm{TH}(\overline{G})$

| Graph | Relation to $\mathrm{TH}(\overline{G})$ | `min c_out` | `max c_in` | Banach–Mazur Ratio | Exact Witness Distance / Gap |
|---|---|---:|---:|---:|---|
| **`C_7`** | **Strictly larger** ($r_0\mathbf{1}_7\notin\mathrm{TH}(\overline{C_7})$) | **`1.018051`** | `1.000000` | **`1.018051`** | `dist_2 = 0.014396`, `sep_gap = 0.014395` (`17.05%` of `TH→QSTAB` gap) |
| **`C̄_7`** | **Strictly smaller** ($\mathbf{1}_7^\top z\le 1/r_0$) | `1.000000` | **`0.982269`** | **`1.018051`** | `dist_2(z*) = 0.022234`, `1^T z* - 1/r_0 = 0.058826` |
| **`H_8`** | **Strictly larger** ($r_0\mathbf{1}_8\notin\mathrm{TH}(\overline{H_8})$) | **`1.013150`** | `1.000000` | **`1.013150`** | `dist_2 = 0.010953`, `sep_gap = 0.010953` |
| **`K_1`** | **Strictly smaller** ($I_8$ cuts off $y_t$) | `1.000000` | **`0.994588`** | **`1.005441`** | `r_0 m(I_8)^T y_t - 1 = 0.005441` |
| `C_5` | Compatible at $k=1$ | `1.000000` | `1.000000` | `1.000000` | `max h_TH = 3.196558`, `r_0·h = 0.980888` |
| `H_1` | Compatible at $k=1$ | `1.000000` | `1.000000` | `1.000000` | `max h_TH = 3.000000`, `r_0·h = 0.920573` |
| `H̄_1` | Compatible at $k=1$ *(see note)* | `1.000000` | `1.000000` | `1.000000` | `max h_TH = 3.046520`, `r_0·h = 0.934848` |

*(Note on `H̄_1 × H_1`: at `r(H̄_1) = 1/(3√2) = 0.235702`, $r(\overline{H_1})\cdot\vartheta(C_9) = 1.027683 > 1$, so forcing $\phi(\overline{H_1}) = 3\sqrt{2}$ similarly forces `D(H_1)` strictly inside $\mathrm{TH}(C_9)$ by `c_in ≤ 0.973062`. On $D_{\mathrm{F1c}}(C_7)$ vs $c\cdot\mathrm{TH}(\overline{C_7})$, `c_out(C_7)^2 = 1.036429 > 1` immediately breaks $C_7^2$.)*

**Unshrunk `conv(TH(Ḡ) ∪ {r_0 1_V})` check on the 4 core products:**
- `C_7 × C_7`: `max h_TH = 3.083872` (`m=[1,1,2,1,2,1,2]`), `r_0·h = 0.946310` (**`SURVIVES`**)
- `C_7 × C̄_7` (`r_0 1_7` × `TH(C_7)`): `max h_TH = 3.317667` (`m=[1]*7`), **`r_0·h = 1.018051` (`FAILS` — forces retraction of `C̄_7`)**
- `C̄_7 × C_7` (`r_0 1_{C̄_7}` × `TH(C̄_7)`): `max h_TH = 2.109916`, `r_0·h = 0.647444` (`SURVIVES`)
- `C̄_7 × C̄_7`: `max h_TH = 2.000000`, `r_0·h = 0.613715` (`SURVIVES`)
- `H_1 × H̄_1` (`r_0 1_{H_1}` × `TH(C̄_9)`): `max h_TH = 2.064178`, `r_0·h = 0.633409` (`SURVIVES`)
- `H̄_1 × H_1` (diagnostic at $r=r_0$): `max h_TH = 4.360090`, `r_0·h = 1.337927` *(note: actual $r(\overline{H_1})\le 1/\alpha(\overline{H_1}) = 0.25$ gives `1.090022`, and at $r(\overline{H_1})=1/\vartheta(C_9)$ gives `1.000000`)*

**Minimal `STAB(C̄_7)` + ray check (`D_min(C_7) := conv(STAB(C̄_7) ∪ {r_0 1_7})`):** satisfies $D_{\min}(C_7)^{\otimes 2}\subseteq\mathrm{STAB}^\circ(C_7^2)$ (`10 r_0^2 = 0.941616 < 1`, `3 r_0 = 0.920573 < 1`) and $D_{\min}(C_7)\otimes D_{\min}(\overline{C_7})\subseteq\mathrm{STAB}^\circ(C_7\boxtimes\overline{C_7})$ (`3 r_0 = 0.920573 < 1`, `7 r_0·(1/(7 r_0)) = 1.0`), confirming the obstruction lies specifically in trying to **preserve a `TH(Ḡ)`-based generator** while protruding outside $\mathrm{TH}(\overline{C_7})$ and $\mathrm{TH}(\overline{H_8})$.

---

## 3. Conclusion

Every `TH(Ḡ)`-anchored modification tested here — `D_∞` without explicit `⊗`-closure, `D_∞^{TH}`, `conv(c·TH(Ḡ) ∪ {r·1_V})`, and `p`-norm-shrunk `T_p(G; t_p) ∪ {r·1_V}` — **fails** to provide a sound, $e_v$-containing, strictly `⊗`-closed generator for `F1c`. Constructing an explicit `F1c` witness requires a genuinely **non-`TH`** convex-corner mechanism (outside both `c·TH(Ḡ)` and `TH(Ḡ)∩H`, able to simultaneously expand on `C_7, H_8` and retract on `C̄_7, K_1` while remaining closed under `⊗` and `f^*`).

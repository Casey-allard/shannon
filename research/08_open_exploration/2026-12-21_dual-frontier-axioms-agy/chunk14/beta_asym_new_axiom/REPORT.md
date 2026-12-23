# Team `Beta-Asym-Spectrum-New-Axiom` — Chunk 14 Report

**Program:** Dual-Frontier First-Principles Program for $\Theta(C_7)$ (`chunk14/beta_asym_new_axiom/`)  
**Reproducibility:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py`  
**Runtime:** `143.08 s`, exit `0`, **zero warnings under `-W error`** (`-m py_compile` clean, `--verify-only` passed without overwriting `results.json`)  
**Deliverables:** [script.py](script.py) · [results.json](results.json) (`148,549` bytes, strict RFC 8259 JSON, `allow_nan=False`, zero compiled binaries, zero `__pycache__`, zero `* 2.*` files, zero arbitrary `time_limit` caps on exact MILPs) · [REPORT.md](REPORT.md)  
**Constants:** $\vartheta(C_7) = 3.3176672074$, $\vartheta(\overline{C_7}) = 2.1099162642$, $\Theta_{\mathrm{LB}}(C_{23}) = 3.2588407547$, $r_0 = 1/\Theta_{\mathrm{LB}} = 0.3068575838$, $1/r_0^2 = 10.6200430648$, $1/r_0^3 = 34.6090291567$ ($\lfloor 1/r_0^3 \rfloor = 34$), $\vartheta(H_8) = 3.3016943424$ ($1/\vartheta(H_8) = 0.3028747959 < r_0$).

---

## Executive Summary

| Mechanism | Verdict | Headline Certified Result |
|---|---|---|
| **M1 — Mutual $\otimes$-Consistency of `F1c` Under Forced Co-Contraction on $H_8$** | **`SURVIVES_EVERYWHERE`** (no `F1c` kill) + **Exact Theorems** | Proved co-homomorphism pullback $f: \overline{H_8} \to \overline{C_7}$ ($f=[0,4,6,3,1,5,5,2]$) automatically preserves $r_0 \mathbf{1}_8 \otimes D_{\mathrm{dyn}}(G) \subseteq \mathrm{STAB}^\circ(H_8 \boxtimes G)$, while pushforward $f_*(\mathrm{TH}(\overline{H_8})) \not\subseteq \mathrm{STAB}^\circ(C_7)$ ($f_*(y_1)_5 = 2 > 1$), making $r_0^2 h_{\mathrm{TH}(\overline{H_8})}(m_{H_8})$ genuinely non-trivial. Proved **exact $\alpha(H_8^3) = 33$**, **$\alpha(H_8 \boxtimes C_7^2) = 33$**, **$\alpha(H_8^2 \boxtimes C_7) = 33$**, **$\alpha(H_8^2 \boxtimes C_5) = 23$**, and **$\alpha(H_8 \boxtimes K_1) = 27$** (all $\le 34 = \lfloor 1/r_0^3\rfloor$). Max certified $r_0^2 h_{\mathrm{TH}(\overline{H_8})}$ is **`0.976061 < 1`** ($h = 10.365813$, $m=[8,8,2,2,2,2,0,8]$) across `H_8^3`, `H_8 x C_7^2`, and `H_8^2 x C_7`. Both polytope kill candidates on `H_8 x C_7^2` (**`[0,3,0,7,7,3,4,3]`**, $h=10.708204$; **`[0,4,0,6,7,3,3,3]`**, $h=10.640779$) are **proved exactly infeasible** by zero-time-limit `HiGHS` MILP (and `10`-IS decomposition in `0.037 s` for the former). |
| **M2(a) — Polynomial-Method / CLP `deg-d` Slice-Rank of $P(x-y)$ & $P(x-y,y-z)$** | **`REFUTED`** ($\ge \mathrm{minrk}_{\mathbb{F}}$ & $> \vartheta(C_7)$) | Proved exact **Vandermonde–Hankel Rank Theorem** on $\mathbb{Z}_p$: $\operatorname{rank}_{\mathbb{F}_p}(P(x-y)) = \deg(P)+1$ for all $\deg P < p$, forcing $\min \operatorname{rank}_{\mathbb{F}_p}(P(x-y)) = |S|+1 = p-\deg(G) \ge \operatorname{minrk}_{\mathbb{F}_p}(G)$ (`C_5/F_5: 3`, `C_7/F_7: 5 > 4`, `Cbar_7/F_7: 3`, `C_13/F_13: 11`). Coupled 2-var $P(x_1-y_1, x_2-y_2)$ never drops below the product rank (`C_5^2/F_5: d=4, rk=9`, `C_7^2/F_7: d=8, rk=25`, `C_7 x Cbar_7 / F_7: d=6, rk=15`). 3-tensor $P(x-y,y-z)$ CLP slice-rank bounds (`C_5/F_5: d=2, UB≤3`, `C_7/F_7: d=6, UB≤7`, `Cbar_7/F_7: d=2, UB≤3`) never beat $\vartheta(C_7)$. |
| **M2(b) — Indefinite / Non-Hermitian Bi-Orthogonal Representation Bounds** | **`REFUTED`** (collapses, fails Gate 1, fails $\boxtimes$, or breaks $<\alpha$) | Proved **Transpose-Invariant Norm Symmetrization Collapse Theorem** ($\inf_{B\in\mathcal{C}}\|B\| = \inf_{B\in\mathcal{C}, B=B^T}\|B\|$), exact $\min \|B\|_* = n$ (dual $W=I_n$) and $\gamma_2^*(B)\ge n$ (both fail Gate 1 on $K_2$), exact $\gamma_2(B) = \|B\|_{1\to\infty} = 1$ (fail Gate 1 on $\overline{K_2}$), and exact conic duality $\vartheta_{\mathrm{nuc}}(G) = \min_{B\in\mathrm{lovM}(G)}\|B\|_{\mathrm{op}} = \sigma_\infty(G)$ (verified across all 14 Gate v9 graphs + $\overline{K_2},\overline{K_3}$ with primal-dual gap $\le 8.2\times 10^{-8}$; fails $\boxtimes$ on $C_5^2: 7.725425 > 5.0$). Dropping symmetry in non-convex **spectral radius $\rho(B)$** breaks **strictly below $\alpha(G)$ over $\mathbb{R}$**: exact nilpotent $K_2\sqcup K_1$ witness $B = [[1,\sqrt{2},1],[-\sqrt{2},1,1],[1,1,1]]$ gives $(B-I)^3 = 0 \Rightarrow \rho(B) = 1.0 < 2 = \alpha$ (plus rational $[[1,1,1],[-2,1,1],[1,1,1]]$ with $\rho=\sqrt{3}=1.732051 < 2$, and real asymmetric witnesses below $\alpha$ on `C_5, C_7, Cbar_7, H_8`). |

---

## 1. Mechanism 1 — `F1c` Mutual $\otimes$-Consistency Under Forced $H_8$ Co-Contraction

### 1.1 Exact $H_8$ Structure & Pullback/Pushforward Theorems
- $H_8 = \overline{\mathrm{Paley}(17)[\{0,1,3,4,5,8,13,16\}]}$: $n = 8$, $|E| = 12$, degree sequence `[2,3,3,2,3,4,4,3]`, $|\mathrm{Aut}(H_8)| = 2$ (orbits `[0,3],[1,2],[4,7],[5,6]`), $\alpha(H_8)=3$, $\vartheta(H_8)=3.301694342418$ ($r_0 \vartheta(H_8) = 1.013150 > 1$), $h_{\mathrm{TH}(\overline{H_8})}(\mathbf{1}_8) = 3.0$ (at $y_1 = [0, 0.5, 0.5, 0, 0, 1, 1, 0]$).
- **Two induced $C_5$ subgraphs:** `(0, 2, 4, 6, 7)` and `(1, 3, 4, 5, 7)`.
- **$r_0 \mathbf{1}_8 \notin \mathrm{TH}(\overline{H_8})$:** $\max\{t : t\mathbf{1}_8 \in \mathrm{TH}(\overline{H_8})\} = 1/\vartheta(H_8) = 0.3028747959 < 0.3068575838 = r_0$. Moreover, $y_{\mathrm{dom}} := \max(y_1, r_0\mathbf{1}_8) \notin \mathrm{STAB}^\circ(H_8)$ (`IS (0,3,5): 2 r_0 + 1 = 1.613715 > 1`).
- **Theorem 1A (Co-Homomorphism Pullback):** $f = [0,4,6,3,1,5,5,2]$ is a homomorphism $\overline{H_8} \to \overline{C_7}$ ($H_8 < C_7$). For any $a,b\ge 0$ and graph $G$, $\Phi = f^{\otimes a} \times \mathrm{id}_{C_7}^{\otimes b} \times \mathrm{id}_G$ maps every $I \in \mathrm{IS}(H_8^a \boxtimes C_7^b \boxtimes G)$ injectively into $\mathrm{IS}(C_7^{a+b} \boxtimes G)$ with identical $G$-fiber profile $m_G(\Phi(I)) = m_G(I)$. Combined with $\mathrm{TH}(\overline{H_8}) \otimes \mathrm{TH}(\overline{G}) \subseteq \mathrm{TH}(\overline{H_8 \boxtimes G})$, we get:
  $$\operatorname{conv}(\mathrm{TH}(\overline{H_8}) \cup \{r_0 \mathbf{1}_8\}) \otimes D_{\mathrm{dyn}}(G) \subseteq \mathrm{STAB}^\circ(H_8 \boxtimes G) \iff r_0 \mathbf{1}_8 \otimes D_{\mathrm{dyn}}(G) \subseteq \mathrm{STAB}^\circ(H_8 \boxtimes G),$$
  which is **automatically implied** by $r_0 \mathbf{1}_7 \otimes D_{\mathrm{dyn}}(G) \subseteq \mathrm{STAB}^\circ(C_7 \boxtimes G)$.
- **Theorem 1B (Pushforward Fails — Why $h_{\mathrm{TH}(\overline{H_8})}$ Is Non-Trivial):** $f_*(y)_v = \sum_{u:f(u)=v} y_u$ does **not** map $\mathrm{TH}(\overline{H_8})$ into $\mathrm{STAB}^\circ(C_7)$, because $y_1 \in \mathrm{TH}(\overline{H_8})$ gives $f_*(y_1)_5 = y_5 + y_6 = 2.0 > 1.0$. Therefore testing $r_0^{a+b} \mathbf{1}_7^{\otimes b} \otimes \mathbf{1}_8^{\otimes a} \otimes \mathrm{TH}(\overline{H_8}) \subseteq \mathrm{STAB}^\circ(H_8^{a+1} \boxtimes C_7^b)$ (equivalently $r_0^{a+b} h_{\mathrm{TH}(\overline{H_8})}(m_{H_8}) \le 1$) is **not** implied by $H_8 < C_7$.

### 1.2 Exact `H_8 ⊠ G` Table (`HiGHS` Zero Time Limits + `K_1` Sandwich Proof)

| Product | $n$ | Exact $\alpha$ | $r_0 \cdot \alpha$ | $r_0 \cdot h_{D(G)}(m_G)$ | $h_{\mathrm{TH}(\overline{H_8})}(m_{H_8}) / \vartheta(G)$ | `F1c` Status |
|---|---:|---:|---:|---:|---:|---|
| `H_8 ⊠ C̄_7` | `56` | **`6`** (`< 7` on $C_7$) | `1.841145` | **`0.920573`** | `0.947905` | `SURVIVES` |
| `H_8 ⊠ C_5` | `40` | **`7`** | `2.148003` | **`0.980888`** | `1.000000` | `SURVIVES` |
| `H_8 ⊠ H_1` | `72` | **`6`** | `1.841145` | **`0.920573`** | `0.968909` | `SURVIVES` |
| `H_8 ⊠ H_8` | `64` | **`10`** | `3.068576` | **`0.993012`** | `0.968157` | `SURVIVES` |
| `H_8 ⊠ C_7` | `56` | **`10`** | `3.068576` | **`0.946310`** | `0.963496` | `SURVIVES` |
| `H_8 ⊠ H̄_1` | `72` | **`13`** | `3.989149` | **`0.934848`** | `0.930157` | `SURVIVES` |
| `H_8 ⊠ K_1` | `648` | **`27`** *(sandwich)* | `8.285155` | **`0.920573`** (`3 r_0`) | — | `SURVIVES` |

*(For `H_8 ⊠ K_1`: $27 = \alpha(H_8)\alpha(K_1) \le \alpha(H_8 \boxtimes K_1) \le \alpha(C_7 \boxtimes K_1) = 27$. For `H_8^2` exact `HiGHS`: $\alpha = 10$, $r_0^2 \alpha = 0.941616$, $r_0 h_{\mathrm{TH}(\overline{H_8})} = 0.993012 < 1$.)*

### 1.3 Higher Powers & Mixed Products (`320..576` Verts; Every Witness Python `0`-Edge & `CLARABEL` Verified)

| Tag | $n$ | Fiber $F$ | `\|I\|` (Chain UB) | Fiber Profile $m$ | $h_{D(F)}(m)$ | $r_0^2 h_{D(F)}(m)$ | Slack |
|---|---:|---|---:|---|---:|---:|---:|
| **`H8^3_size`** | `512` | `H_8` | **`33` (`=33` exact!)** | `[4,5,6,5,5,2,2,4]` | `10.118337` | `0.952759` | `0.047241` |
| **`H8^3_y8822`** | `512` | `H_8` | `29` (`33`) | `[5,8,2,2,2,2,0,8]` | **`10.365813`** | **`0.976061`** | `0.023939` |
| `H8^3_y7733` | `512` | `H_8` | `28` (`33`) | `[4,8,2,2,2,2,0,8]` | `10.365813` | `0.976061` | `0.023939` |
| **`H8xC7^2_size`** | `392` | `H_8` | **`33` (`=33` exact!)** | `[4,5,5,5,5,0,4,5]` | `10.344701` | `0.974073` | `0.025927` |
| **`H8xC7^2_y8822`** | `392` | `H_8` | `29` (`33`) | `[1,8,6,2,2,2,0,8]` | **`10.365813`** | **`0.976061`** | `0.023939` |
| `H8xC7^2_c5a` | `392` | `H_8` | `29` (`33`) | `[5,3,5,3,4,0,4,5]` | `10.344701` | `0.974073` | `0.025927` |
| `H8xC7^2_c5b` | `392` | `H_8` | `27` (`33`) | `[2,4,2,5,5,5,0,4]` | `10.344701` | `0.974073` | `0.025927` |
| **`H8^2xC7_size`** | `448` | `C_7` | **`33` (`=33` exact!)** | `[4,6,4,5,5,4,5]` | `10.094113` | `0.950478` | `0.049522` |
| **`H8^2xC7_y8822`** | `448` | `H_8` | `27` (`33`) | `[2,8,3,2,2,2,0,8]` | **`10.365813`** | **`0.976061`** | `0.023939` |
| `H8^2xCb7_size` | `448` | `C̄_7` | `20` (`22`)* | `[3,4,7,4,0,0,2]` | `10.000000` | `0.941616` | `0.058384` |
| `H8^2xCb7_skew` | `448` | `C̄_7` | `20` (`22`) | `[0,0,0,0,0,10,10]` | `10.000000` | `0.941616` | `0.058384` |
| **`H8^2xC5_size`** | `320` | `C_5` | **`23` (`=23` exact!)** | `[4,5,4,5,5]` | `10.344701` | `0.974073` | `0.025927` |
| `H8xC7xCb7_size` | `392` | `C̄_7` | `21` (`22`) | `[2,4,5,4,3,2,1]` | `10.113926` | `0.952343` | `0.047657` |
| `H8xC7xCb7_skew` | `392` | `C̄_7` | `20` (`22`) | `[0,0,0,0,0,10,10]` | `10.000000` | `0.941616` | `0.058384` |
| `H8^2xH1_size` | `576` | `H_1` | `20` (`21`) | `[1,0,1,3,6,5,2,1,1]` | `10.000000` | `0.941616` | `0.058384` |

*(Note: $\alpha(H_8^3) = \alpha(H_8 \boxtimes C_7^2) = \alpha(H_8^2 \boxtimes C_7) = 33 < 34 = \lfloor 1/r_0^3\rfloor$, giving $r_0^3 \cdot 33 = 0.953508 < 1$. All `y8822` witnesses beat $C_5 \boxtimes C_7^2$'s `10.344701` via `[8,8,2,2,2,2,0,8]` → `10.365813`, still safely below $1/r_0^2 = 10.620043$.)*

### 1.4 Exact Infeasibility Proofs of Kill-Candidate $H_8$ Profiles on `H_8 ⊠ C_7^2`
Even after adding exact induced-$C_5$ cuts (`c5a ≤ 23, c5b ≤ 23`), the integer polytope of $H_8 \boxtimes C_7^2$ still contains profiles beating $1/r_0^2 = 10.620043$ on `h_{TH(H̄_8)}`. Both top kill candidates are **proved exactly infeasible** (zero `time_limit` caps):
1. **`m = [0, 3, 0, 7, 7, 3, 4, 3]`** (`sum = 27`, $h_{\mathrm{TH}(\overline{H_8})} = 10.708204 = 4+3\sqrt{5}$, $r_0^2 h = 1.008301$):
   - Zero-time-limit `HiGHS` MILP (`294` vars, `Z_7^2` pin on `u=4`): **`Infeasible` (`status=2`, `37.55 s`)**.
   - Independent exact `10`-IS decomposition (`980` `10`-ISs, `3` orbits `[392,392,196]`): **`0` hits (`0.037 s`)**.
2. **`m = [0, 4, 0, 6, 7, 3, 3, 3]`** (`sum = 26`, $h_{\mathrm{TH}(\overline{H_8})} = 10.640779$, $r_0^2 h = 1.001953$):
   - Zero-time-limit `HiGHS` MILP (`294` vars, `Z_7^2` pin on `u=4`): **`Infeasible` (`status=2`, `26.64 s`)**.

---

## 2. Mechanism 2(a) — Polynomial-Method / CLP `deg-d` Slice-Rank (`F_2, F_3, F_5, F_7, Q`)

### 2.1 Exact Vandermonde–Hankel Rank Theorem (`PROVED`)
For any circulant graph $G$ on $\mathbb{Z}_p$ ($p$ prime) with non-edge difference set $S \subset \mathbb{F}_p^*$, and any $P(t) = \sum_{k=0}^d c_k t^k \in \mathbb{F}_p[t]$ of degree $d < p$, the matrix $M_{xy} = P(x-y)$ factors in the invertible Vandermonde basis $V$ as $M = V^\top H V$, where $H_{a,b} = c_{a+b}\binom{a+b}{b}(-1)^b$ ($0$ for $a+b > d$) is upper anti-triangular with **all anti-diagonal entries nonzero mod $p$**. Hence:
$$\operatorname{rank}_{\mathbb{F}_p}(P(x-y)) = \deg(P) + 1, \qquad \min_{\substack{P\in\mathbb{F}_p[t] \\ P(0)\neq 0,\, P|_S=0}} \operatorname{rank}_{\mathbb{F}_p}(P(x-y)) = |S| + 1 = p - \deg(G) \ge \operatorname{minrk}_{\mathbb{F}_p}(G).$$

| Graph | $p$ | $\|S\|$ | `deg(P)` | `rank(P(x-y))` over $\mathbb{F}_p$ | Exact circulant ranks (`F_2, F_3, F_5, F_7, Q`) | Note |
|---|---:|---:|---:|---:|---|---|
| `C_5` | `5` | `2` | `2` | **`3`** | `4, 4, 3, 4, 4` | Exact $\mathrm{minrk}_{\mathbb{F}_2}(C_5) = 3 < 4$ |
| `C_7` | `7` | `4` | `4` | **`5`** | `6, 6, 6, 5, 6` | Strictly $> \mathrm{minrk}(C_7) = 4 > \vartheta$ |
| `C̄_7` | `7` | `2` | `2` | **`3`** | `3, 6, 6, 3, 6` | Matches $X^3+X+1$ over $\mathbb{F}_2$ |
| `H̄_1` (`C_9`) | — | — | — | — | `7, 7, 7, 7, 7` | $f=1+X+X^8$ divides $X^2+X+1$ |
| `C_13` | `13` | `10` | `10` | **`11`** | `12, 12, 12, 12, 12` | $\gg \vartheta(C_{13}) = 6.404169$ |

*(Calibration check: `G_27` satisfies exact $\operatorname{rank}_{\mathbb{Q}}(A_{G_{27}} - I_{27}) = 7 < 9 = \vartheta(G_{27})$.)*

### 2.2 Coupled Bivariate `P(x_1-y_1, x_2-y_2)` & 3-Tensor `P(x-y, y-z)` CLP Slice-Rank
- **Coupled bivariate** (no tensor factorization assumed):
  - `C_5^2 / F_5`: min feasible `d = 4`, exact Vandermonde–Hankel rank **`= 9` (`= 3^2`)**.
  - `C_7^2 / F_7`: min feasible `d = 8`, exact Vandermonde–Hankel rank **`= 25` (`= 5^2`)**.
  - `C_7 ⊠ C̄_7 / F_7`: min feasible `d = 6`, exact Vandermonde–Hankel rank **`= 15` (`= 5 × 3`)**.
- **3-tensor `P(x-y, y-z)` CLP slice-rank bounds:**
  - `C_5 / F_5`: min `d = 2` (`6/24` forbidden triples) $\Rightarrow$ `CLP_UB ≤ 3`.
  - `C_7 / F_7`: min `d = 6` (`18/48` forbidden triples) $\Rightarrow$ `CLP_UB ≤ 7` ($\gg \mathrm{minrk}=4 > \vartheta$).
  - `C̄_7 / F_7`: min `d = 2` (`6/48` forbidden triples) $\Rightarrow$ `CLP_UB ≤ 3`.

**Verdict:** Polynomial-degree restriction never beats `minrk_F(G)` on any tested graph or product and stays strictly above $\vartheta(C_7)$ on `C_7`.

---

## 3. Mechanism 2(b) — Indefinite / Non-Hermitian Bi-Orthogonal Bounds

### 3.1 Exact Theorems (`PROVED`)
1. **Transpose-Invariant Norm Symmetrization Collapse (Theorem 2B):** For any norm $\|\cdot\|$ with $\|B^\top\| = \|B\|$ (including $\|\cdot\|_*$, $\|\cdot\|_{\mathrm{op}}$, $\|\cdot\|_{S_p}$, $\|\cdot\|_{1\to\infty}$, $\|\cdot\|_F$, $\gamma_2$, $\gamma_2^*$, numerical radius $w$) and symmetric constraint set $\mathcal{C} = \mathcal{C}^\top$, $\inf_{B\in\mathcal{C}} \|B\| = \inf_{B\in\mathcal{C}, B=B^\top} \|B\|$ via $B_s = \frac{1}{2}(B + B^\top)$.
2. **Exact Nuclear-Norm & Dual-$\gamma_2$ Bounds (Theorem 2C):** Without symmetry or PSD, any $B$ with $\operatorname{diag}(B) = \mathbf{1}_n$ satisfies $\|B\|_* \ge |\operatorname{tr}(B)| = n$ (dual certificate $W = I_n$, $\|W\|_{\mathrm{op}} = 1$) and $\gamma_2^*(B) \ge \langle B, I_n\rangle/\gamma_2(I_n) = n$ — both fail Gate 1 on $K_2$ (`2 > 1`).
3. **Exact SVD Bi-Orthogonal Identities (Theorem 2D):** $\inf_{U^\top V=B} \|U\|_F\|V\|_F = \|B\|_*$, $\inf_{U^\top V=B}\|U\|_{\mathrm{op}}\|V\|_{\mathrm{op}} = \|B\|_{\mathrm{op}}$, $\inf_{U^\top V=B}\|U\|_{2\to\infty}\|V\|_{2\to\infty} = \gamma_2(B)$.
4. **Conic Duality of Non-PSD Lovász (Theorem 2E):** $\vartheta_{\mathrm{nuc}}(G) := \max\{\mathbf{1}^\top X \mathbf{1} : \|X\|_* \le 1, X_E = 0\} = \min_{B\in\mathrm{lovM}(G)} \|B\|_{\mathrm{op}} = \sigma_\infty(G)$.
5. **Non-Symmetric Spectral Radius $\rho(B)$ Breaks Below $\alpha(G)$ Over $\mathbb{R}$ (Theorem 2F):** On $K_2 \sqcup K_1$ ($\alpha = 2$), the exact real matrix
   $$B = \begin{pmatrix} 1 & \sqrt{2} & 1 \\ -\sqrt{2} & 1 & 1 \\ 1 & 1 & 1 \end{pmatrix} \in \mathrm{lovM}(K_2 \sqcup K_1)$$
   satisfies $(B - I_3)^3 = 0$ (`||N^3||_F = 1.29e-15`), giving **$\rho(B) = 1.0 < 2 = \alpha$** (and rational $B_{10}=-2$ gives $\rho = \sqrt{3} = 1.732051 < 2$). Numerical real asymmetric witnesses also break strictly below $\alpha$: `K_2⊔K_1: 1.000001 < 2`, `C_5: 1.360269 < 2`, `C_7: 1.814650 < 3`, `C̄_7: 1.828777 < 2`, `H_8: 1.956812 < 3`.

### 3.2 Full 14-Graph Gate v9 (+ Gate 1 `K̄_2, K̄_3`) Screen (`CLARABEL` Dual-Certified)

| Graph | $n$ | $\alpha$ | $\vartheta$ | `op_asym` (`lovM`) | `op_sym` ($\sigma_\infty$) | `ϑ_nuc` dual | `gap` | `‖B‖_*` (`fit/lovM`) | `γ_2` (`fit/lovM`) | `‖B‖_{1→∞}` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `K̄_2` | `2` | `2` | `2.000000` | `2.000000` | `2.000000` | `2.000000` | `1.4e-10` | `2` | `1` | `1` |
| `K̄_3` | `3` | `3` | `3.000000` | `3.000000` | `3.000000` | `3.000000` | `1.2e-08` | `3` | `1` | `1` |
| `K_2` | `2` | `1` | `1.000000` | `1.000000` | `1.000000` | `1.000000` | `3.0e-09` | `2` | `1` | `1` |
| `P_6` | `6` | `3` | `3.000000` | `3.000000` | `3.000000` | `3.000000` | `2.0e-08` | `6` | `1` | `1` |
| `C_5` | `5` | `2` | `2.236068` | `2.236068` | `2.236068` | `2.236068` | `2.5e-08` | `5` | `1` | `1` |
| `C_7` | `7` | `3` | `3.317667` | `3.317667` | `3.317667` | `3.317667` | `6.1e-09` | `7` | `1` | `1` |
| `C̄_7` | `7` | `2` | `2.109916` | `2.109916` | `2.109916` | `2.109916` | `4.0e-08` | `7` | `1` | `1` |
| **`C_5^2`** | `25` | `5` | `5.000000` | **`7.725425`** | **`7.725425`** | **`7.725425`** | `1.4e-08` | `25` | `1` | `1` |
| `C_7^2` | `49` | `10` | `11.006916` | *(Thm 2B)* | `19.647476`* | *(Thm 2B)* | — | `49` | `1` | `1` |
| `C_7⊠C̄_7` | `49` | `7` | `7.000000` | *(Thm 2B)* | `19.647474`* | *(Thm 2B)* | — | `49` | `1` | `1` |
| **`H_1`** | `9` | `2` | `2.064178` | **`2.156973`** | **`2.156973`** | **`2.156973`** | `2.8e-09` | `9` | `1` | `1` |
| `H̄_1` | `9` | `4` | `4.360090` | `4.360090` | `4.360090` | `4.360090` | `2.6e-09` | `9` | `1` | `1` |
| **`H_8`** | `8` | `3` | `3.301694` | **`3.304578`** | **`3.304578`** | **`3.304578`** | `8.2e-08` | `8` | `1` | `1` |
| `K_1` | `81` | `9` | `9.000000` | *(Thm 2B)* | `9.000000`* | *(Thm 2B)* | — | `81` | `1` | `1` |
| `G_27` | `27` | `6` | `9.000000` | `9.000000` | `9.000000` | `9.000000` | `9.0e-10` | `27` | `1` | `1` |
| `C_13` | `13` | `6` | `6.404169` | `6.404169` | `6.404169` | `6.404169` | `1.2e-08` | `13` | `1` | `1` |

*(Asterisk `*` denotes symmetric `sigma_inf` references from Chunk 12; exact equality holds by Theorem 2B.)*

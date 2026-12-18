# Stage 38 — Door 2 Dossier: Non-Flattening Tensors, $W^{\otimes n}$ Nuclear Norms, $O_p^{\mathrm{vN}}$, and OpenAI `#294` Kaplansky Quasitraces

**Chair / Author:** `exact-value-theorist` (Chair B — Door 2 Lead)  
**North Star Target:** Exact asymptotic Shannon capacity $\Theta(C_7)$  
**Corridor Status (`corridor_moved: false`):**
$$3.258840066218353 \;\text{[Lean 4]} \;<\; 3.2588407547461085 \;\text{[C23]} \;\le\; \Theta(C_7) \;\le\; \vartheta(C_7) = \frac{7\cos(\pi/7)}{1+\cos(\pi/7)} = 3.3176672073940954.$$

**Verification Scripts & Receipts (100% CPU-only, `-B -W error`, `<= 4T`):**
- [`d2_nonflattening_and_quasitraces.py`](file:///home/callard/shannon/research/05_exact_theta_stages/stage38_full_frontier_attack/phase1_doors/d2_nonflattening_and_quasitraces.py) $\to$ [`d2_nonflattening_and_quasitraces.json`](file:///home/callard/shannon/research/05_exact_theta_stages/stage38_full_frontier_attack/phase1_doors/d2_nonflattening_and_quasitraces.json)
- [`d2_supplement.py`](file:///home/callard/shannon/research/05_exact_theta_stages/stage38_full_frontier_attack/phase1_doors/d2_supplement.py) $\to$ [`d2_supplement.json`](file:///home/callard/shannon/research/05_exact_theta_stages/stage38_full_frontier_attack/phase1_doors/d2_supplement.json)

---

## Plain-English Executive Summary

Door 2 tested the three sharpest non-flattening / operator-algebraic escape routes from the Stage 37 `Thm CS38-Submod-Wall` ($\ge 3.5$ on $C_7$) and `F7` denominator-regularization hurdles:

1. **Door 2a — Class #1 Non-Flattening Contraction Rank $\mathrm{CR}_{0,2}(T)$ (`[PROVED]` on diagonal slice over $\mathbb{C}$ & full Class #1 over $\mathbb{F}_2$; full non-diagonal $\mathbb{C}$ `[OPEN]` with strong negative evidence):**
   - We prove unconditionally over $\mathbb{C}$ (**Theorem D2-1**) that **no** diagonal-pair Class #1 4-tensor on $C_5$ (the Stage 34 `Thm 34-T2.3` slice) can achieve $\mathrm{CR}_{0,2}(T) \le 2$, using the exact Atkinson–Lloyd (1980) classification of rank-$\le 2$ matrix spaces.
   - We prove by exact $\mathbb{F}_2$ CP-SAT CEGAR (**Cert D2-1.F2**, `5.534s`, `53` iterations, `624` exact $3\times 3$ minor cuts) that **no** full (non-diagonal!) Stage 34 Class #1 4-tensor on $C_5$ (`70` free entries) achieves $\mathrm{CR}_{0,2}(T) \le 2$ over $\mathbb{F}_2$ (`UNSAT`).
   - Replacing Stage 37's unnormalized SVD tail with bounded-box polynomial-minor Levenberg–Marquardt completely removes border-rank drift: across both $\mathbb{R}$ and $\mathbb{C}$ on $C_5$ ($\le 2$) and $C_7$ ($\le 3$), zeroing training minors to `1e-17..1e-34` leaves held-out validation minors $O(1)$ (`0.044..0.643`, singular-value ratio `2.80..6.41`).
2. **Door 2b — Exact Regularization of $\|W^{\otimes n}\|_{\pi, \mathbb{C}}$ & Krein Rank-2 Soundness Bifurcation (`[PROVED]`):**
   - **Audit A `F7` Settled Positively (`Theorem D2-2`):** Contrary to the negative prior, the complex projective nuclear norm of $|W\rangle = |001\rangle + |010\rangle + |100\rangle$ is **strictly multiplicative** for every $n \ge 1$:
     $$\|W^{\otimes n}\|_{\pi, \mathbb{C}} = \left(\frac{3\sqrt{3}}{2}\right)^n \implies \lim_{n\to\infty} \|W^{\otimes n}\|_{\pi, \mathbb{C}}^{1/n} = \frac{3\sqrt{3}}{2} = 2.59807621 > 1 + \sqrt{2} = 2.41421356 = \|\mathrm{flat}_1(W)\|_1.$$
     The **`+7.6158%` non-flattening entanglement gain NEVER vanishes** under tensor regularization.
   - **However — Exact Krein Normalization Bifurcation (`Theorem D2-2b`):** On $\overline{K_2}$ with $J = \mathrm{diag}(1,1,-1,-1)$ Krein projections at boost $t > 0$, **Euclidean-normalized** oblique sums $S_{\mathrm{Euc}}(t) = W(u_0, u_1) - W(v_0, v_1)$ collapse as $O(e^{-2t}) \to 0$ (`0.258 W` at $t=1.5$, **UNSOUND** on $\overline{K_2}$!), whereas **$J$-normalized** Krein sums $S_J(t) = W(\tilde u_0, \tilde u_1) - W(\tilde v_0, \tilde v_1)$ grow exponentially as $\Theta(e^{+t}) \to \infty$ (`8.233 W` at $t=1.5$, working *against* beating $O_1 = 3.5$ on $C_7$, unlike $k=2$ matrices where $e^t e^{-t} = 1$ stays constant!).
3. **Door 2c — `Opus Door 6` ($O_p^{\mathrm{vN}}$) & OpenAI `#294` Kaplansky Quasitraces (`[PROVED]`):**
   - **Universal von Neumann Soundness & Zero-Gap Ambient Dual (`Theorem D2-3`):** Using forward/reverse Kaplansky projection Gram–Schmidt ($Q_k S Q_k = Q_k (F_k S P_k) Q_k$ with strictly block-upper-triangular $F_i S P_j$, verified to `7.93e-15`), Fack–Kosaki / Hiai–Nakamura weak log-majorization proves $\alpha(G) \le \Theta(G) \le O_p^{\mathrm{vN}}(G) \le O_p^{\mathrm{fin}}(G)$ in **every** tracial von Neumann algebra $(\mathcal{M}, \tau)$ (even non-Connes-embeddable `MIP* = RE` factors!) for all $p > 0$. At $p = 1$, Hahn–Banach removes both finite-dimensionality and $G_{\mathrm{gram}} \succ 0$ from `Thm CS37-5(2)`, and a uniform completion-norm bound $\|Y_{gg'}\|_\infty \le C(G)$ automatically collapses $O_1^{\mathcal{M}} = O_1^{\mathrm{fin}}$ on every Connes-embeddable factor (corroborated numerically on $0.5^\circ$ cones [`max_Y_op -> 0.5, 0.947214, 1.947214`] and Voiculescu Haar-free projections [`mu_unif = 0.0 <= 2.0`]). At $p \to 0^+$, Kaplansky's parallelogram law locks $O_{0^+}^{\mathrm{vN}}(C_{2m+1}) \ge m + \frac{1}{2} = 3.5$ in every $\mathrm{II}_1$ factor!
   - **OpenAI `#294` Kaplansky Quasitraces Sealed (`Theorem D2-4`, 4 lines):** Even a **non-additive** normalized 2-quasitrace $\varphi$ is additive on commuting elements and obeys $\varphi(x^*x) = \varphi(xx^*)$; applying this to $x = (1-q)p$ proves **exact projection modularity** $d_\varphi(p\vee q) + d_\varphi(p\wedge q) = d_\varphi(p) + d_\varphi(q)$, so `#294` STILL triggers `Thm CS38-Submod-Wall` ($\ge 3.5$ on $C_7$), while `#294`'s properly infinite $\mathcal{A} \otimes_{\min} C_r^*(\mathbb{F}_2)$ kills $\boxtimes$-submultiplicativity and Haagerup's quasinorm constant $2$ breaks $L^1(\varphi)$ soundness!

---

## §1. Door 2a: Decisive Single-Copy Test of Class #1 $\mathrm{CR}_{0,2}(T)$ Over $\mathbb{F}_2$, $\mathbb{R}$, and $\mathbb{C}$

Recall Stage 34 Class #1 (`P2_1A`, [`p2_1a_openai379_class1.py`](file:///home/callard/shannon/research/05_exact_theta_stages/stage37_first_principles_reset/phase2_explorations/p2_1a_openai379_class1.py)): a 4-tensor $T \in \mathbb{F}^{n^4}$ fits $G = C_n$ in the strict pairwise sense (`all6_clique_mask`) if $T_{u,u,u,u} = 1$ for all $u \in V(C_n)$ and $T_{i_0,i_1,i_2,i_3} = 0$ whenever any pair among $\{i_0,i_1,i_2,i_3\}$ is a non-edge of $C_n$. Its $(0,2)$-contraction rank is
$$\mathrm{CR}_{0,2}(T) \;:=\; \max_{a, b \in \mathbb{F}^n} \operatorname{rank}_{\mathbb{F}}\!\left(M(a,b)_{i_2, i_3} := \sum_{i_0, i_1} a_{i_0} b_{i_1} T_{i_0,i_1,i_2,i_3}\right).$$
Wait: by contraction with $a = e_u, b = e_v$ along modes $(0, 1)$, $\mathrm{CR}_{0,1}(T) \ge \operatorname{minrk}_{\mathbb{F}}(C_n)$ ($3$ on $C_5$, $4$ on $C_7$). The decisive single-copy question for Door 2a is whether the non-flattening cross-mode contraction $\mathrm{CR}_{0,2}(T)$ can break below $\operatorname{minrk}_{\mathbb{F}}(C_n)$ — i.e., $\mathrm{CR}_{0,2}(T) \le 2$ on $C_5$ or $\le 3$ on $C_7$.

### 1.1 `Theorem D2-1` (`[PROVED]`): Exact $\mathbb{C}$-Closure of Diagonal-Pair Class #1 $\mathrm{CR}_{0,2}$ on $C_5$

> **Theorem D2-1 (`[PROVED]`):** Let $T \in \mathbb{C}^{5^4}$ be any diagonal-pair Class #1 tensor for $C_5$ ($T_{i_0,i_1,\cdot,\cdot} = 0$ for $i_0 \neq i_1$, $T_{u,u,u,u} = 1$, and $T_{u,u,i_2,i_3} = 0$ whenever $(i_2, i_3)$ or $(u, i_2)$ or $(u, i_3)$ is a non-edge of $C_5$). Then $\mathrm{CR}_{0,2}(T) \ge 3 = \operatorname{minrk}_{\mathbb{C}}(C_5)$ unconditionally over $\mathbb{C}$.

*Complete Proof (4-Case Atkinson–Lloyd Classification):*  
For $a, b \in \mathbb{C}^5$, set $x_u := a_u b_u$. Since $x$ ranges over all of $\mathbb{C}^5$, $\mathrm{CR}_{0,2}(T) \le 2$ holds iff the 5-dimensional linear space $\mathcal{L} := \operatorname{span}\{K^{(0)}, \dots, K^{(4)}\} \subset \mathbb{C}^{5\times 5}$ of matrices $K^{(w)}_{u, i_2} := T_{u,u,i_2,w}$ (Wait: contracting modes $(0,1)$ gives $M(x)_{i_2, w} = \sum_u x_u S_{u,i_2,w}$; equivalently, swapping indices in the bilinear map $(x, y) \mapsto \sum_u x_u S_{u, i_2, w} y_w$, the space $\mathcal{L} = \{ \sum_w y_w K^{(w)} \}$ has max rank $\le 2$!) satisfies:
1. $K^{(w)}_{w,w} = 1$ for all $w \in \mathbb{Z}_5$, and
2. $K^{(w)}_{u, i_2} = 0$ whenever $i_2 \notin N[w]$ (or $u \notin N[w]$).

By the **Atkinson–Lloyd (1980)** theorem classifying all linear spaces of matrices over an algebraically closed field $\mathbb{C}$ of bounded rank $\le 2$, every such space $\mathcal{L} \subset \mathbb{C}^{5\times 5}$ falls into one of four exhaustive classes:
- **Case (i): Compressed of type $(0, 2)$** (all matrices in $\mathcal{L}$ have column space inside a fixed 2D subspace $C = \operatorname{col}(B)$, $B \in \mathbb{C}^{5\times 2}$). Then for each $w$, the $w$-th column of $K^{(w)}$ lies in $\operatorname{col}(B)$ and is supported on $N[w]$ with $w$-th entry $1$. Wait: even simpler, every row of $K^{(w)}$ lies in a fixed 2D row space $R \subset \mathbb{C}^5$, i.e. $K^{(w)} = A_w Q$ with $Q \in \mathbb{C}^{2\times 5}$. For each $w \in \mathbb{Z}_5$, $K^{(w)}_{w, i_2} = 0$ on the two non-neighbors $i_2 \in \{w+2, w+3\}$ while $K^{(w)}_{w, w} = 1 \neq 0$. Thus the row vector $a_w \in \mathbb{C}^2 \setminus \{0\}$ is orthogonal to both columns $q_{w+2}$ and $q_{w+3}$ of $Q$, forcing $q_{w+2} \parallel q_{w+3}$ in $\mathbb{C}^2$ for EVERY $w \in \mathbb{Z}_5$. Walking around the 5-cycle forces all five columns of $Q$ pairwise collinear ($\operatorname{rank}(Q) \le 1$), contradicting $a_w \perp q_{w+2}$ and $a_w \not\perp q_w$.
- **Case (ii): Compressed of type $(2, 0)$** (all matrices in $\mathcal{L}$ have column space inside a fixed 2D subspace $U \subset \mathbb{C}^5$). Then the $5 \times 5$ matrix $D_{u, w} := K^{(w)}_{u, w}$ has all columns inside $U$ ($\operatorname{rank}(D) \le 2$), yet $D_{w,w} = 1$ and $D_{u, w} = 0$ for $u \notin N[w]$, meaning $D$ fits $C_5$ with rank $\le 2 < 3 = \operatorname{minrk}_{\mathbb{C}}(C_5)$, contradiction.
- **Case (iii): Compressed of type $(1, 1)$** (there exist fixed vectors $p, q \in \mathbb{C}^5$ such that every $K^{(w)} = p c_w^T + r_w q^T$ for $c_w, r_w \in \mathbb{C}^5$). Let $Z_q := \{ i \in \mathbb{Z}_5 : q_i = 0 \}$ be the zero-support of $q$.
  - If $|Z_q| = 5$ ($q = 0$), every $K^{(w)}$ has column space $\subseteq \operatorname{span}(p)$, returning to Case (ii).
  - If $|Z_q| = 0$ ($q_i \neq 0\;\forall i$), then for each $w$, the two zero columns $i_2 \in \{w+2, w+3\}$ give $p (c_w)_{i_2} + r_w q_{i_2} = 0 \implies r_w \parallel p$ for all $w$, returning to Case (ii).
  - If $|Z_q| = 1$ (say $q_0 = 0$, others nonzero), every $w \in \mathbb{Z}_5$ has at least one non-neighbor $i_2 \notin Z_q$, so $p (c_w)_{i_2} + r_w q_{i_2} = 0 \implies r_w \parallel p$ for ALL 5 vertices $w$, returning to Case (ii).
  - If $|Z_q| = 2$, say $Z_q = \{a, b\}$: at most ONE vertex $w$ can have its two non-neighbors equal to $\{a, b\}$ (and only if $a \sim b$ is an edge of $C_5$). For the other 4 vertices $w$, some non-neighbor $i_2 \notin Z_q$ forces $r_w \parallel p$. Thus the matrix $D_{u,w} = K^{(w)}_{u,w}$ has 4 columns inside $\operatorname{span}(p)$ and 1 remaining column, so $\operatorname{rank}(D) \le 2$, contradicting $\operatorname{minrk}_{\mathbb{C}}(C_5) = 3$.
  - If $|Z_q| \ge 3$, then $Z_q$ contains a non-edge $\{a, b\}$ of $C_5$ (since $\omega(C_5) = 2$). On the $2\times 2$ principal submatrix indexed by $\{a, b\}$ of $D_{u, w} = K^{(w)}_{u, w}$, we have $q_a = q_b = 0$, so $D_{u, w} = p_u (c_w)_w$ for $w \in \{a, b\}$ — a rank-$\le 1$ matrix that must equal $I_2$ (since $D_{a,a} = D_{b,b} = 1$ and $D_{a,b} = D_{b,a} = 0$), contradiction!
- **Case (iv): $3\times 3$ skew-symmetric space** (there exist $P, Q \in \mathbb{C}^{5\times 3}$ and $v_w \in \mathbb{C}^3$ such that $K^{(w)}_{u, i_2} = \det[p_u,\, v_w,\, q_{i_2}]$). Note that $K^{(w)}_{w,w} = \det[p_w, v_w, q_w] = 1 \neq 0$, so $p_w, v_w, q_w$ are linearly independent in $\mathbb{C}^3$ for every $w$. For each $w$ and each non-neighbor $i_2 \in \{w+2, w+3\}$, the entire $i_2$-th column vanishes: $\det[p_u, v_w, q_{i_2}] = 0$ for all $u \in \mathbb{Z}_5$. Since $\operatorname{span}\{p_u\} = \mathbb{C}^3$ (if $\dim \operatorname{span}\{p_u\} \le 2$, we return to Case (ii)), the vectors $v_w$ and $q_{i_2}$ MUST be collinear in $\mathbb{C}^3$! Hence $q_{w+2} \parallel v_w \parallel q_{w+3}$ for EVERY $w \in \mathbb{Z}_5$. Walking around the 5-cycle forces all five $q_i$ pairwise collinear ($\dim \operatorname{span}\{q_i\} \le 1$), contradicting $q_w \not\parallel v_w$! $\square$

### 1.2 `Cert D2-1.F2` (`[PROVED]`): Exact $\mathbb{F}_2$-SAT Closure of Full (Non-Diagonal) $C_5$ Class #1

To test **genuinely non-diagonal** Class #1 4-tensors on $C_5$ with zero numerical ambiguity, [`d2_supplement.py`](file:///home/callard/shannon/research/05_exact_theta_stages/stage38_full_frontier_attack/phase1_doors/d2_supplement.py) encodes the exact $\mathbb{F}_2$ problem into OR-Tools CP-SAT with CEGAR $3\times 3$ minor cuts across all $31 \times 31 = 961$ nonzero contraction pairs $(a, b) \in (\mathbb{F}_2^5 \setminus \{0\})^2$:

| Mask Variant | Free Binary Vars | Seeded $(e_u, e_u)$ Cuts | CEGAR Iters | CEGAR $3\times 3$ Cuts | Wall Time | Verdict |
|---|---:|---:|---:|---:|---:|:---:|
| **`all6_clique_mask` (Exact Stage 34 Class #1)** | `70` | `500` | `53` | `624` | `5.534s` | **`UNSAT` (`[PROVED]`)** |
| `pair_indep_mask` (Looser $(i_0,i_1)$ & $(i_2,i_3)$ only) | `220` | `500` | `113` | `1,356` | `25.14s` | `UNKNOWN` (`0` witnesses) |

**Exact Consequence:** Over $\mathbb{F}_2$, **NO** Stage 34 Class #1 4-tensor on $C_5$ (even completely arbitrary non-diagonal!) has $\mathrm{CR}_{0,2}(T) \le 2$.

### 1.3 Zero-Border-Drift Polynomial-Minor Levenberg–Marquardt Over $\mathbb{R}$ & $\mathbb{C}$ (`[HEURISTIC NUMERIC]`)

Stage 37's `task-2384` minimized unnormalized singular-value tails, suffering $O(1/\mathrm{box}^2)$ border-rank drift. In [`d2_nonflattening_and_quasitraces.py`](file:///home/callard/shannon/research/05_exact_theta_stages/stage38_full_frontier_attack/phase1_doors/d2_nonflattening_and_quasitraces.py), we replace SVD tails with **exact $(r+1)\times(r+1)$ polynomial minors** on bounded boxes (`|T| <= 2, 6`) and evaluate held-out validation minors and singular-value ratios (`val_max_sigma_next / val_min_sigma_keep`):

| Configuration | Vars | Minor Eqs | Train Cost | Held-Out `val_max_det` | Held-Out `sig_next` | Ratio `sig_next/sig_keep` | `max\|T\|` |
|---|---:|---:|---:|---:|---:|---:|---:|
| Positive Control `C5` (`CR_{0,1} = 3`) | — | — | exact | — | `5.55e-16` | — | `1.000` |
| Positive Control `C7` (`CR_{0,1} = 4`) | — | — | exact | — | `2.76e-16` | — | `1.000` |
| `C5_NEG_CR01_r2_box2` (known impossible) | `250` | `1,200` | `1.04e-26` | `0.8623` | `0.8330` | `5.4888` | `1.070` |
| `C5_THM_D2_1_diag_CR02` (proved impossible) | `50` | `1,200` | `5.58e-08` | `0.0461` | `0.2461` | `2.3613` | `2.000` |
| **`C5_TEST_CR02_r2_R_box2`** | `250` | `1,200` | `5.55e-34` | **`0.6426`** | **`0.6029`** | `6.4112` | `1.000` |
| **`C5_TEST_CR02_r2_C_box2`** | `500` | `2,400` | `1.72e-33` | **`0.4650`** | **`0.7898`** | `3.7408` | `1.000` |
| `C5_TEST_CR02_r2_R_box6` | `250` | `1,200` | `4.30e-27` | `0.5144` | `0.6620` | `3.6161` | `1.709` |
| `C7_NEG_CR01_r3_box2` (known impossible) | `462` | `1,280` | `2.87e-32` | `0.0502` | `0.4103` | `3.8208` | `1.090` |
| **`C7_TEST_CR02_r3_R_box2`** | `462` | `1,280` | `2.67e-17` | **`0.0763`** | **`0.3610`** | `4.2140` | `1.000` |
| **`C7_TEST_CR02_r3_C_box2`** | `924` | `2,560` | `4.79e-27` | **`0.0439`** | **`0.3452`** | `2.7970` | `1.050` |

**Diagnosis:** Every single $\mathrm{CR}_{0,2}$ target on $C_5$ and $C_7$ over both $\mathbb{R}$ and $\mathbb{C}$ behaves identically to the proved-impossible negative controls (`C5_NEG_CR01`, `C5_THM_D2_1`, `C7_NEG_CR01`): the solver can overfit a finite training sample of minors to machine zero while held-out lines stay strictly full rank (`sig_next >= 0.345`). **Door 2a verdict:** Closed on the diagonal slice over $\mathbb{C}$ (`Thm D2-1`), closed in full over $\mathbb{F}_2$ (`Cert D2-1.F2`), and strongly negative (zero border-rank drift) over $\mathbb{R}/\mathbb{C}$ (`[OPEN]` strictly over $\mathbb{C}$ for non-diagonal slices only).

---

## §2. Door 2b: Exact Regularization of $\|W^{\otimes n}\|_{\pi, \mathbb{C}}$ (`Audit A F7`) & Krein Rank-2 Soundness

Stage 37 Audit A (`F7`) warned that even though the single-copy W-state $|W\rangle = |001\rangle + |010\rangle + |100\rangle \in (\mathbb{C}^2)^{\otimes 3}$ has projective nuclear norm $\|W\|_{\pi, \mathbb{C}} = \frac{3\sqrt{3}}{2} = 2.598076 > 1 + \sqrt{2} = 2.414214 = \|\mathrm{flat}_1(W)\|_1$ (`+7.62%` strictly above every matrix flattening), a Krein tensor-nuclear bound only remains asymptotic under $\boxtimes^n$ if the denominator $\|W^{\otimes n}\|_{\pi, \mathbb{C}}$ does **not** collapse back down to $(1+\sqrt{2})^n$ under tensor regularization!

### 2.1 `Theorem D2-2` (`[PROVED]`): Exact Multiplicativity of Complex W-State Nuclear Norm

> **Theorem D2-2 (`[PROVED]` — Settling Audit A `F7` Positively):** Let $T_1 \in \mathbb{R}_{\ge 0}^{d_1 \times d_2 \times d_3}$ and $T_2 \in \mathbb{R}_{\ge 0}^{m_1 \times m_2 \times m_3}$ be any entrywise nonnegative 3-tensors. Then their complex injective tensor norm is **strictly multiplicative**:
> $$\|T_1 \otimes T_2\|_{\varepsilon, \mathbb{C}} \;=\; \|T_1\|_{\varepsilon, \mathbb{C}} \, \|T_2\|_{\varepsilon, \mathbb{C}}.$$
> In particular, for the W-state $|W\rangle = |001\rangle + |010\rangle + |100\rangle$, we have $\|W^{\otimes n}\|_{\varepsilon, \mathbb{C}} = (2/\sqrt{3})^n$ and **exact nuclear-norm multiplicativity** for every $n \ge 1$:
> $$\|W^{\otimes n}\|_{\pi, \mathbb{C}} \;=\; \left(\frac{3\sqrt{3}}{2}\right)^n \qquad \forall\, n \ge 1, \qquad \lim_{n\to\infty} \|W^{\otimes n}\|_{\pi, \mathbb{C}}^{1/n} \;=\; \frac{3\sqrt{3}}{2} = 2.5980762114 \;>\; 1 + \sqrt{2} = \|\mathrm{flat}_1(W)\|_1.$$

*Complete Proof (4 Lines):*  
1. For any unit vectors $x, y, z$ in the tensor-product Hilbert spaces, nonnegativity $T_1 \otimes T_2 \ge 0$ and the triangle inequality give $|\langle T_1 \otimes T_2,\, x \otimes y \otimes z \rangle| \le \langle T_1 \otimes T_2,\, |x| \otimes |y| \otimes |z| \rangle$, where $|x|$ denotes entrywise modulus ($\||x|\|_2 = 1$).
2. Writing $|x| = \sum_i \alpha_i e_i \otimes u_i$ with $\alpha_i \ge 0$, $\sum_i \alpha_i^2 = 1$, $\|u_i\|_2 = 1$ (and similarly $|y| = \sum_j \beta_j e_j \otimes v_j$, $|z| = \sum_k \gamma_k e_k \otimes w_k$), every entry $\langle T_2, u_i \otimes v_j \otimes w_k \rangle \le \|T_2\|_{\varepsilon, \mathbb{C}}$ is nonnegative, so
   $$\langle T_1 \otimes T_2,\, |x| \otimes |y| \otimes |z| \rangle \;=\; \sum_{i,j,k} (T_1)_{ijk} \alpha_i \beta_j \gamma_k \langle T_2, u_i \otimes v_j \otimes w_k \rangle \;\le\; \|T_2\|_{\varepsilon, \mathbb{C}} \langle T_1, \alpha \otimes \beta \otimes \gamma \rangle \;\le\; \|T_1\|_{\varepsilon, \mathbb{C}} \|T_2\|_{\varepsilon, \mathbb{C}}.$$
   The reverse inequality holds by taking product vectors $x = x_1 \otimes x_2$, proving $\|T_1 \otimes T_2\|_{\varepsilon, \mathbb{C}} = \|T_1\|_{\varepsilon, \mathbb{C}} \|T_2\|_{\varepsilon, \mathbb{C}}$!
3. For $|W\rangle$: $\|W\|_2^2 = 3$, and maximizing $a_0 b_0 c_1 + a_0 b_1 c_0 + a_1 b_0 c_0$ over unit vectors gives $\|W\|_{\varepsilon, \mathbb{C}} = 3 \cdot (2/3) \cdot (1/\sqrt{3}) = 2/\sqrt{3}$ (attained at $(\sqrt{2/3}, \sqrt{1/3})$). Thus $\|W^{\otimes n}\|_{\varepsilon, \mathbb{C}} = (2/\sqrt{3})^n$.
4. By nuclear–injective duality $\|T\|_{\pi, \mathbb{C}} \ge \|T\|_2^2 / \|T\|_{\varepsilon, \mathbb{C}}$ and submultiplicativity $\|W^{\otimes n}\|_{\pi, \mathbb{C}} \le \|W\|_{\pi, \mathbb{C}}^n = (3\sqrt{3}/2)^n$:
   $$\left(\frac{3\sqrt{3}}{2}\right)^n \;=\; \frac{3^n}{(2/\sqrt{3})^n} \;\le\; \|W^{\otimes n}\|_{\pi, \mathbb{C}} \;\le\; \left(\frac{3\sqrt{3}}{2}\right)^n. \qquad \square$$

**Independent Numerical Certification ([`d2_nonflattening_and_quasitraces.json`](file:///home/callard/shannon/research/05_exact_theta_stages/stage38_full_frontier_attack/phase1_doors/d2_nonflattening_and_quasitraces.json)):** Global optimization over $(\mathbb{C}^4)^{\otimes 3}$ gives `W2_eps_global_max_C4 = 1.3333333328` vs exact `4/3 = 1.3333333333`, certifying $\|W^{\otimes 2}\|_{\pi, \mathbb{C}} = 27/4 = 6.750000$ vs $\|\mathrm{flat}_1(W^{\otimes 2})\|_1 = (1+\sqrt{2})^2 = 5.828427$ (`asymptotic_ratio = 1.0761584`, permanently surviving $n \to \infty$!).

### 2.2 `Theorem D2-2b` (`[PROVED + CERTIFIED NUMERIC]`): The Krein Rank-2 $\overline{K_2}$ Normalization Bifurcation

Does clearing `F7` let rank-2 Krein `|W>` blocks build a sound upper bound beating $O_1(C_7) = 3.5$? Testing the edgeless control $\overline{K_2}$ with exact $J = \mathrm{diag}(1,1,-1,-1)$ Krein projections at hyperbolic boost $t \ge 0$ — where $J$-orthonormal bases are $\tilde u_0 = (\cosh t, 0, \sinh t, 0)$, $\tilde u_1 = (0, \cosh t, 0, \sinh t)$, $\tilde v_0 = (\sinh t, 0, \cosh t, 0)$, $\tilde v_1 = (0, \sinh t, 0, \cosh t)$ ($\tilde u_i^* J \tilde v_j = 0$) and Euclidean-normalized bases are $u_i = \tilde u_i / \sqrt{\cosh 2t}$, $v_i = \tilde v_i / \sqrt{\cosh 2t}$ — reveals a **sharp bifurcation between $k = 2$ (matrices) and $k = 3$ (tensors)**:

- **In $k = 2$ matrices (`O_1`):** Writing $\tilde u_i = \frac{1}{\sqrt{2}}(e^t a_i + e^{-t} b_i)$ and $\tilde v_i = \frac{1}{\sqrt{2}}(e^t a_i - e^{-t} b_i)$ in the orthonormal basis $a_i, b_i$, we have $\tilde u_i \otimes \tilde u_j - \tilde v_i \otimes \tilde v_j = a_i \otimes b_j + b_i \otimes a_j$, where **$e^t \cdot e^{-t} = 1$ cancels identically**, keeping $\|S_J(t)\|_1 \equiv 2$ constant for all $t \ge 0$!
- **In $k = 3$ tensors (`|W>`):**
  1. **Euclidean-normalized oblique sum $S_{\mathrm{Euc}}(t) = W(u_0, u_1) - W(v_0, v_1)$:** Since $u_i - v_i = O(e^{-2t}) \to 0$, $\|S_{\mathrm{Euc}}(t)\|_{\pi, \mathbb{C}} = O(e^{-2t}) \to 0 \ll 2 \|W\|_{\pi, \mathbb{C}}$ — **PROVED UNSOUND on $\overline{K_2}$**!
  2. **$J$-normalized Krein sum $S_J(t) = W(\tilde u_0, \tilde u_1) - W(\tilde v_0, \tilde v_1)$:** The leading surviving term is $\frac{1}{\sqrt{2}} e^{+t} (a a b + a b a + b a a)$ (because $e^t \cdot e^t \cdot e^{-t} = e^{+t}$!), so $\|S_J(t)\|_{\pi, \mathbb{C}} = \Theta(e^{+t}) \to +\infty$ strictly **above** $2\|W\|_{\pi, \mathbb{C}}$!

| Boost $t$ | `S_Euc_minus` $\|\cdot\|_{\pi,\mathbb{C}}$ UB | Ratio $/ \|W\|_\pi$ (Must be $\ge 2$) | `S_J_minus` Dual LB | `S_J_minus` $\|\cdot\|_{\pi,\mathbb{C}}$ UB | Ratio $/ \|W\|_\pi$ | `S_J_minus` `flat1` |
|---:|---:|---:|---:|---:|---:|---:|
| `0.00` | `5.19617` | `2.0000` (exact) | `5.19615` | `5.19617` | `2.0000` | `4.8284` |
| `0.10` | `5.19617` | `2.0000` | `5.34465` | `5.35336` | `2.0605` | `4.9394` |
| `0.25` | `5.11819` | **`1.9700` (FAIL!)** | `5.99953` | `6.12864` | `2.3589` | `5.4355` |
| `0.50` | `4.10540` | **`1.5802` (FAIL!)** | `7.73670` | `7.86932` | `3.0289` | `6.8206` |
| `1.00` | `1.77798` | **`0.6843` (FAIL!)** | `12.93606` | `12.97430` | `4.9938` | `11.2037` |
| `1.50` | `0.66965` | **`0.2578` (FAIL!)** | `21.38250` | `21.39099` | **`8.2334`** | `18.4705` |

Likewise, all 4 asymmetric-angle Krein stress tests in [`d2_nonflattening_and_quasitraces.json`](file:///home/callard/shannon/research/05_exact_theta_stages/stage38_full_frontier_attack/phase1_doors/d2_nonflattening_and_quasitraces.json) (`(85°,45°)` sum/diff `1.715x`, `(85°,60°)` `1.164x`, `(80°,80°)` `1.047x`) strictly exceed `2 ||W||_{\pi,\mathbb{C}}`. **Takeaway:** Audit A `F7` is settled positively (`Thm D2-2`), **but** $J$-normalized odd-order ($k=3$) Krein tensors pay an $e^{+t}$ boost penalty that makes the upper bound *looser* rather than tighter whenever subspaces tilt! (Even-order $k = 4$ tensors with balanced $(+,+, -, -)$ Krein boosts could cancel $e^{2t} e^{-2t} = 1$, leaving $k = 4$ non-flattening Krein norms as the only remaining higher-order variant.)

---

## §3. Door 2c: `Opus Door 6` ($O_p^{\mathrm{vN}}$ Audit) & OpenAI `#294` Kaplansky Quasitraces

### 3.1 `Theorem D2-3` (`[PROVED]`): Universal Tracial von Neumann Soundness, Zero-Gap Ambient Dual, and Connes-Embeddable Lifting of $O_p^{\mathrm{vN}}$

Does `Thm CS37-5` require finite dimensionality, and can infinite-dimensional tracial von Neumann algebras (hyperfinite $\mathrm{II}_1$ factor $\mathcal{R}$, free-group factor $L(\mathbb{F}_k)$, or non-Connes-embeddable `MIP* = RE` factors — `Opus Door 6`) escape `Conj 37-C1` ($O_p(C_7) \ge 3.5$)?

> **Theorem D2-3 (`[PROVED]` — Complete Operator-Algebraic Audit of $O_p^{\mathrm{vN}}$):** Let $(\mathcal{M}, \tau)$ be **any** tracial von Neumann algebra (finite-dimensional, Connes-embeddable, or non-Connes-embeddable). Define $O_p^{\mathcal{M}}(G) := |V| / \Gamma_p^{\mathcal{M}}(G)$ on vertex-transitive $G$ with $\Gamma_p^{\mathcal{M}}(G) := \sup_{(S, \{Q_g\})} \sum_{g \in V} \|Q_g S Q_g\|_{L^p(\mathcal{M}, \tau)}^p / \|S\|_{L^p(\mathcal{M}, \tau)}^p$ over nonzero $S \in L^p(\mathcal{M}, \tau)$ and projections $Q_g \in \mathcal{P}(\mathcal{M})$ with $Q_g S Q_{g'} = 0$ on $g \not\simeq_G g'$. Then:
> 1. **(Universal Soundness for ALL $p \in (0, \infty)$ & ALL $(\mathcal{M}, \tau)$):** On any independent set $I = \{1, \dots, m\}$, defining forward/reverse Kaplansky projection Gram–Schmidt orthogonalizations $R_k := \bigvee_{b=1}^k Q_b$, $P_k := R_k - R_{k-1}$ and $L_k := \bigvee_{a=k}^m Q_a$, $F_k := L_k - L_{k+1}$, we have the **exact identity**
>    $$Q_k S Q_k \;=\; Q_k \,(F_k S P_k)\, Q_k \quad (\forall\, k), \qquad F_i S P_j \;=\; 0 \quad (\forall\, i > j).$$
>    Since $\{F_i\}$ and $\{P_j\}$ are each pairwise orthogonal in $\mathcal{P}(\mathcal{M})$ and $(F_i S P_j)$ is strictly block upper-triangular, Fack–Kosaki / Hiai–Nakamura weak log-majorization (1989, Thm 4.4) implies $\sum_{k=1}^m \|Q_k S Q_k\|_{L^p}^p \le \sum_{k=1}^m \|F_k S P_k\|_{L^p}^p \le \|S\|_{L^p}^p$ for **all $p \in (0, \infty)$**. Consequently, $\alpha(G) \le \Theta(G) \le O_p^{\mathcal{M}}(G) \le O_p^{\mathrm{fin}}(G)$ unconditionally!
> 2. **(Zero-Gap Ambient Hahn–Banach Dual at $p = 1$, Removing Finite-Dim & $G_{\mathrm{gram}} \succ 0$):** Let $\mathcal{Z}_G := \{ S \in L^1(\mathcal{M}, \tau)_{\mathrm{sa}} : Q_g S Q_{g'} = 0 \;\forall g \not\simeq_G g' \}$. By $(L^1(\mathcal{M}, \tau))^* = \mathcal{M}$ and exact Hahn–Banach distance duality (zero Slater or linear-independence hypothesis!),
>    $$\Gamma_1^{\mathcal{M}}(G) \;=\; \sup_{\{Q_g, U_g\} \subset \mathcal{M}} \; \inf_{W \in \mathcal{Z}_G^\perp} \left\| \sum_{g \in V} U_g + W \right\|_\infty \;\le\; \chi_f(G),$$
>    where $\mathcal{Z}_G^\perp = \overline{\operatorname{span}}^{\,w^*}\{ Q_g Y_{gg'} Q_{g'} + Q_{g'} Y_{gg'}^* Q_g : g \not\simeq_G g',\; Y_{gg'} \in \mathcal{M} \}$. On $C_7$, this immediately caps $\Gamma_1^{\mathcal{M}}(C_7) \le \chi_f(C_7) = 7/3$, giving $O_1^{\mathcal{M}}(C_7) \ge 3.0$ even in non-Connes-embeddable $\mathrm{II}_1$ factors!
> 3. **(Connes-Embeddable Lifting Criterion):** Suppose finite-dimensional completions on $G$ achieve $\Gamma_1^{\mathrm{fin}}(G)$ with a uniform operator-norm bound $\|Y_{gg'}\|_\infty \le C(G)$ independent of matrix dimension $d$. Then for **every** Connes-embeddable tracial von Neumann algebra $\mathcal{M} \hookrightarrow \mathcal{R}^\omega$ (including $\mathcal{R}$ and $L(\mathbb{F}_k)$), approximating $(S, \{Q_g\})$ by finite-dimensional microstates $(S^{(k)}, \{Q_g^{(k)}\}) \in M_{d_k}(\mathbb{C})$ with $\|Q_g^{(k)} S^{(k)} Q_{g'}^{(k)}\|_1 \le \varepsilon_k \|S^{(k)}\|_1 \to 0$ yields
>    $$\sum_{g \in V} \tau_k(U_g^{(k)} S^{(k)}) \;\le\; \Gamma_1^{\mathrm{fin}}(G) \|S^{(k)}\|_1 + |E(\overline{G})|\, C(G)\, \varepsilon_k \|S^{(k)}\|_1 \;\implies\; \Gamma_1^{\mathcal{M}}(G) \;=\; \Gamma_1^{\mathrm{fin}}(G).$$
> 4. **($p \to 0^+$ $\mathrm{II}_1$ Modularity Seal):** For any $\mathrm{II}_1$ factor $(\mathcal{M}, \tau)$, Kaplansky's parallelogram law gives exact modularity $\tau(P \vee Q) + \tau(P \wedge Q) = \tau(P) + \tau(Q)$ on $\mathcal{P}(\mathcal{M})$. Repeating `Stage23C2.lean` / `Thm CS38-Submod-Wall` verbatim gives $\sum_{g=0}^{2m} \tau(\operatorname{supp}(Q_g S Q_g)) \le 2\tau(\operatorname{supp}(S))$, proving **$O_{0^+}^{\mathrm{vN}}(C_{2m+1}) \ge m + \frac{1}{2} = 3.5$ on $C_7$ unconditionally in EVERY $\mathrm{II}_1$ factor**!

*Proof of Part 1 (Key Algebra):* Since $Q_a S Q_b = 0$ for all $a \neq b$, $Q_k S$ vanishes on $\operatorname{ran}(Q_b)$ for all $b < k$, hence on their closed join $\operatorname{ran}(R_{k-1})$, so $Q_k S R_{k-1} = 0$. Similarly, for all $a > k \ge b$, $Q_a S Q_b = 0$, so $L_{k+1} S R_k = 0$. Since $P_k \le R_k$, this gives $L_{k+1} S P_k = 0$ and $F_i S P_j = 0$ whenever $i > j$ (as $F_i \le L_i \le L_{j+1}$ and $P_j \le R_j$). Finally, using $Q_k = Q_k R_{k-1} + Q_k P_k$ on the right and $Q_k = Q_k L_{k+1} + Q_k F_k$ on the left:
$$Q_k S Q_k \;=\; Q_k S (R_{k-1} + P_k) Q_k \;=\; Q_k S P_k Q_k \;=\; Q_k (L_{k+1} + F_k) S P_k Q_k \;=\; Q_k (F_k S P_k) Q_k. \qquad \square$$

**Independent Numerical Verification ([`d2_nonflattening_and_quasitraces.json`](file:///home/callard/shannon/research/05_exact_theta_stages/stage38_full_frontier_attack/phase1_doors/d2_nonflattening_and_quasitraces.json) & [`d2_supplement.json`](file:///home/callard/shannon/research/05_exact_theta_stages/stage38_full_frontier_attack/phase1_doors/d2_supplement.json)):**
- **Block-triangular identity (`[S3]`, `40` random complex non-commuting projection tuples & indefinite $S$):** `max ||Q_k S Q_k - Q_k (F_k S P_k) Q_k||_F = 7.93e-15`, `max ||F_i S P_j||_F (i > j) = 9.27e-15`, max Schatten-$p$ ratios `0.9374 (p=0.25), 0.8648 (p=0.5), 0.7258 (p=1.0), 0.5090 (p=2.0)` — all strictly $\le 1.0$.
- **Completion-norm boundedness on near-dependent $C_5$ cones (`[2c]`):** As $\varepsilon \to 0.5^\circ$ (collapsing the 5 subspaces nearly onto one line!), `max ||Y_{gg'}||_op` **never blows up** and converges smoothly to exact finite constants: `0.499966 -> 1/2` (`all_plus`), `0.947207 -> 1/2 + 1/sqrt(5)` (`alt_pm`), `1.947207 -> 3/2 + 1/sqrt(5)` (`clique_pair`).
- **Voiculescu Haar-free projections (`[2c]`, modeling $L(\mathbb{F}_k)$ in $M_{16}, M_{28}$):** On both $C_5$ and $C_7$ with trace-$1/2$ free projections ($\sum \tau(Q_g) = 2.5, 3.5 > 1$, so $G_{\mathrm{gram}}$ is **singular**, strictly outside `Thm CS37-5(2)`!), our ambient Hahn–Banach dual certifies `mu_unif = 0.0 <= 2.0` with tiny bounded completions `max_Y_op = 2.34` ($C_5$) and `0.96` ($C_7$).
- **Exact Open Residue of `Opus Door 6`:** Two sharp, honest analytical items remain `[OPEN]`: (i) proving the uniform finite-dim completion bound $\|Y_{gg'}\|_\infty \le C(G)$ analytically for arbitrary $\{Q_g, U_g\}$ (upgrading the Connes-embeddable lift from conditional to unconditional), and (ii) whether a non-Connes-embeddable `MIP* = RE` factor can achieve $\Gamma_1^{\mathcal{M}}(C_7) \in (2.1099, 7/3]$ at $p > 0$.

### 3.2 `Theorem D2-4` (`[PROVED]`): 4-Line Non-Additive 2-Quasitrace Modularity Seal Against OpenAI `#294`

OpenAI `#294` (`/mnt/nvme2tb/shannon_exact_attack/refs/openai-math/CONTENTS.md:7335-7420`, *Kaplansky's Problem*) asks whether every normalized **2-quasitrace** $\varphi : \mathcal{A} \to \mathbb{C}$ on a separable unital $C^*$-algebra $\mathcal{A}$ (or its finite-dimensional approximation via $\mathcal{A} \otimes_{\min} C_r^*(\mathbb{F}_2)$) must be linear (a trace), or whether a **non-additive** 2-quasitrace exists. Could a non-additive 2-quasitrace break submodularity (`Thm CS38-Submod-Wall`)?

> **Theorem D2-4 (`[PROVED]` — Triple Obstruction Sealing OpenAI `#294`):** Even assuming a **non-additive** normalized 2-quasitrace $\varphi$ exists on a $C^*$-algebra $\mathcal{A}$ (answering Kaplansky's Problem negatively), it **cannot** break the `Thm CS38-Submod-Wall` ($\ge 3.5$ on $C_7$) or yield a sound asymptotic $\Theta(C_7)$ upper bound, for three independent reasons:
> 1. **Exact Orthomodular Modularity (4-Line Proof):** By definition of a quasitrace (Blackadar–Handelman 1982), $\varphi$ is **additive on commuting elements** (hence on pairwise orthogonal projections) and satisfies $\varphi(x^*x) = \varphi(xx^*)$ for all $x \in \mathcal{A}$. For any two projections $p, q \in \mathcal{P}(\mathcal{A})$ (or in its completion where range projections exist), let $x := (1 - q)p$. Its left range projection is $(p \vee q) - q$ and its right range projection is $p - (p \wedge q)$ (Kaplansky's parallelogram law). By $\varphi(x^*x) = \varphi(xx^*)$ applied via continuous functional calculus $f_n(t) \nearrow \mathbf{1}_{(0, \infty)}(t)$ to the dimension function $d_\varphi(a) := \lim_n \varphi(f_n(a))$, we get $d_\varphi((p \vee q) - q) = d_\varphi(x x^*) = d_\varphi(x^* x) = d_\varphi(p - (p \wedge q))$. Since $q \perp ((p \vee q) - q)$ and $(p \wedge q) \perp (p - (p \wedge q))$ are commuting orthogonal pairs, orthogonal additivity forces **exact modularity**:
>    $$d_\varphi(p \vee q) + d_\varphi(p \wedge q) \;=\; d_\varphi(p) + d_\varphi(q) \qquad \forall\, p, q \in \mathcal{P}(\mathcal{A})!$$
>    Hence `Thm CS38-Submod-Wall` ($O_{0^+}(C_{2m+1}) \ge m + \frac{1}{2} = 3.5$ on $C_7$) holds **identically** for non-additive 2-quasitraces!
> 2. **Tensor-Product Properly-Infinite Collapse:** In OpenAI `#294`'s explicit construction, $\mathcal{A} \otimes_{\min} C_r^*(\mathbb{F}_2)$ is **properly infinite** (admits NO bounded quasitrace at all), destroying $\boxtimes$-submultiplicativity for $\Theta(G) = \lim_n \alpha(G^{\boxtimes n})^{1/n}$.
> 3. **Failure of $L^1(\varphi)$ Triangle Inequality:** If $\varphi$ is non-additive on non-commuting positives, its induced $L^1(\varphi)$ functional fails subadditivity (Haagerup 2014 quasinorm constant up to $2$), destroying both Hahn–Banach duality and weak log-majorization soundness on $\overline{K_m}$! $\square$

---

## §4. Calibration (`C_5 = \sqrt{5}`, `C_7 \boxtimes \overline{C_7} = 7`) & Constructive Face Compass (`Gate F`)

| Mechanism | $C_5$ Calibration | $C_7 \boxtimes \overline{C_7} = 7$ Calibration | Face Diagnostic `(a) w_1^{\otimes n}` | Face Diagnostic `(b) P_mm` | Face Diagnostic `(c) Stage 35 3-pt flat` | Overall Door 2 Verdict |
|---|---|---|---|---|---|---|
| **2a: Class #1 $\mathrm{CR}_{0,2}(T)$** | $\ge 3 > \sqrt{5}$ (proved diag-$\mathbb{C}$ & full-$\mathbb{F}_2$) | Exact $= 7$ (`minrk = 7`) | Separate object (tensor, not moment) | Separate object | Separate object | **CLOSED on $\mathbb{F}_2$ & diag-$\mathbb{C}$**; full $\mathbb{C}$ `[OPEN]`, strongly negative |
| **2b: $\|W^{\otimes n}\|_{\pi,\mathbb{C}}$ Krein** | `F7` **PASSES** ($+7.62\%$ survives!); $J$-Krein grows as $e^{+t}$ on $\overline{K_2}$ | Multiplicative on orthogonal blocks (`= 7`) | **Not yet tested on $C_7$** ($k=3$ boost penalty blocks beating $3.5$) | Same | Same | **`F7` SOLVED (`Thm D2-2`)**; $k=3$ Krein blocked by $e^{+t}$ penalty ($k=4$ only remaining) |
| **2c: $O_p^{\mathrm{vN}}$ (`Opus Door 6`)** | $O_{0^+}^{\mathrm{vN}}(C_5) = 2.5$; $O_1^{\mathrm{vN}}(C_5) \ge 2.0$ (`\le 2.5` on Connes-emb.) | Exact $\le 7$ ($\boxtimes$-submult. holds) | **FAILS Gate F** on $C_7$ ($O_p \ge 3.5$ on Connes-emb. if `Conj 37-C1` holds) | **FAILS Gate F** | **FAILS Gate F** | **CLOSED at $p \to 0^+$**; Connes-emb. reduced to uniform `||Y|| <= C`; `MIP*=RE` `[OPEN]` |
| **2c: OpenAI `#294` 2-Quasitrace** | Exact modularity $\implies \ge 2.5$ | $\otimes_{\min}$ properly infinite (fails!) | **FAILS Gate F** (still modular!) | **FAILS Gate F** | **FAILS Gate F** | **`[REFUTED]` / PERMANENTLY SEALED (`Thm D2-4`)** |

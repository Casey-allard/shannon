# Move 152 Phase 1 — Track 4 (`H3` $G_{27}$ Positive-Control Decision: `GQ(2,4)` Flattening-Rank & Filtration Obstructions + Full-$27^4$ Kempf–Ness Audit)

> **Chair:** `additive-harmonic` (Chair 2) · **Base commit:** `fc62357abe7016f712b1fc73e1d9484c5d3cdc8d` · **Corridor (UNCHANGED):**
> $3.258840066218353\text{ [Lean 4]} < 3.258858884021\text{ [Ocean]} < \Theta(C_7) \le \vartheta(C_7) = 3.317667207394$.
>
> **DECISION VERDICT: BURY `H3` (`Class U` clique-fitting 4-tensors) AS A $C_7$ UPPER-BOUND ROUTE — STEP 4 ON $C_7^{\boxtimes 2}$ REMAINS LOCKED.**
> 1. **Opus 5.5's Flattening-Rank $\le 8$ Shortcut (`Lemma 4B`) is UNCONDITIONALLY REFUTED (`proved` + `computer-assisted (exact)`):** Using a new characteristic-free **Single-Line Exact Decomposition Lemma (Theorem 4.1)** on `GQ(2,4)`, we prove (**Theorem 4.2**) that **every** clique-fitting 4-tensor $T$ on $G_{27}$ (symmetric or non-symmetric, over **any** field $\mathbb{F}$) satisfies $R_0 + R_1 + R_2 + R_3 \ge 36$, $\max_m R_m \ge 9$, at most one mode has $R_m < 9$, equality $R_0 = R_1 = R_2 = R_3 = 9$ holds **if and only if** $T \simeq_{\mathrm{GL}_{27}(\mathbb{F})^4} \langle 9 \rangle_4$ (a 9-line spread, $F^\theta = 9$), and $\prod_{m=0}^3 R_m(T)^{\theta_m} \ge 9$ unconditionally across the entire central bulk $\max_m \theta_m \le \frac{\log 3}{\log(9/2)} \approx 0.730423$ of $\Delta_3$ (tightened to `0.802576` if $\operatorname{minrk}_{\mathbb{C}}(G_{27}) = 7$).
> 2. **All Common-Flag 2-Step Filtrations at $\theta_{\mathrm{unif}}$ are UNCONDITIONALLY CLOSED $> 9.0$ (`proved`):** Every clique-fitting 4-tensor $T$ on $G_{27}$ lying in ANY common-flag 2-step filtration $0 \subset U_0 \subset U_1 \subseteq \mathbb{C}^{27}$ (all three nontrivial weight caps $d \in \{1, 2, 3\}$ in $U_1 / U_0$: $W_4$-type, $\mathrm{EPR}$-type, and weight-$\le 3$) has Gibbs-filtration bound strictly above `9.0`: $\ge 2^{13/4} = 9.513657$ (**Theorem 4.3**, $d=1$), $\ge 2\sqrt{21} = 9.165151$ (**Theorem 4.4**, $d=2$), and $\ge 4 \cdot 3^{3/4} = 9.118028$ ($d=3$).
> 3. **Exact Sharp $\theta$-Dichotomy — The Asymmetric Haemers-Lift Corner $\max_m \theta_m > \frac{\log 3}{\log(27/7)} \approx 0.813831$ (`proved`) — and Why It Does NOT Rescue `H3` on $C_7$:** For every $\theta \in \Delta_3$ with $\theta_0 > \log(3)/\log(27/7) \approx 0.813831$, the explicit rank-$(7,27,27,27)$ Haemers asymmetric lift $T^{\mathrm{Haemers}}_{i,j,k,l} := (I - A_{G_{27}})_{i,j}\,\delta_{j,k}\,\delta_{j,l}$ achieves exact $\Phi_\theta(G_{27}) \le F^\theta(T^{\mathrm{Haemers}}) = 7^{\theta_0} 27^{1-\theta_0} < 9$ (**Theorem 4.5**; e.g., at $\theta_* = (\frac{5}{6}, \frac{1}{18}, \frac{1}{18}, \frac{1}{18})$, exact value $(7^5 \cdot 27)^{1/6} = 8.766152 < 9.0$, passing $C_5 \ge 2.256616 > \sqrt{5}$ and $\overline{C_7} \ge 3^{5/6} = 2.498050 > 2.109916$). **However**, this corner is simply Haemers' $\operatorname{minrk}_{\mathbb{C}}$ ($\Phi_{(1,0,0,0)} \equiv \operatorname{minrk}_{\mathbb{C}}$) lifted with zero sub-flattening collapse: quantum entropy subadditivity + $\operatorname{minrk}_{\mathbb{C}}(C_7) = 4$ unconditionally proves $\Phi_\theta(C_7) \ge 4^{(1+2\theta_0)/3} > 3.367726 > \vartheta(C_7)$ across the ENTIRE symmetric-tail window $\theta_0 > 0.813831$ (and for ALL $n \ge 1$ when $\theta_0 \ge 0.935941$ via Bucket 16 $\mathcal{H}_f^{\mathbb{C}}(C_7) = 7/2$), while on $C_7^{\boxtimes 2}$ the identical Haemers lift gives $\ge 12^{5/6} 49^{1/6} = 15.171099$ (`16.217559` at $\operatorname{minrk}=13$) $\gg \vartheta(C_7)^2 = 11.006916$.
> 4. **Full-$27^4$ Riemannian Kempf–Ness + Danskin Bilevel + Minimum-Rank `GQ(2,1)` Grid Audit (`numerical`):** Closing Move 151 `KT-H3`'s blind spot (which never ran Kempf–Ness or $\mathrm{GL}_{27}^4$ changes on any tensor of rank $> 12$), every single non-spread `G_27` candidate tested on `wick` and locally — 19 structured families (including Move 111's `9 K_3 + EPR`, balanced-mode EPR, `W_4`, signed 45-tri, complex $\omega_3$/chiral-$i$, Haemers-spread hybrid), 6 minimum-rank `R = 11..14` `GQ(2,1)`-grid tensors, and 8 Danskin bilevel runs across 5 $\theta$-slices — snaps immediately onto its semistable flattening-rank plateau (`9, 11, 13, 14, 21, 27`) with **zero** sub-flattening drop below `9.0` for any $\max_m \theta_m \le 0.70$.

---

## 0. Prior-Art Lookup & Broken Hidden Assumptions (`AGENTS.md` Rule 2)

Dual prior-art lookup (`scripts/atlas_query.py --search`, `scripts/archive_search.py`) plus direct inspection of:
- [`kt_h3_classu_4tensor.py`](../../2027-01-02_move151-deep-reset-prior-art-invention-council/scripts/kt_h3_classu_4tensor.py) & [`kt_h3_results.json`](../../2027-01-02_move151-deep-reset-prior-art-invention-council/data/kt_h3_results.json) (Move 151 Phase 3),
- [`TRACK3_S3_ASSOCIATIVE_NONPSD.md`](../../2026-12-31_move111-constructive-repair-hn-tunneling/phase1_moves/TRACK3_S3_ASSOCIATIVE_NONPSD.md) (Move 111 `5 K_2 / P_3` Windmill),
- [`00_OPUS55_PREFLIGHT_VETTING.md`](../phase0_blueprint/00_OPUS55_PREFLIGHT_VETTING.md#L112-L136) (Opus 5.5 Beat-0A Lemmas `4A–4B`),
- Bucket 16 ($\mathcal{H}_f^{\mathbb{F}}(C_7^{\boxtimes d}) = (7/2)^d$; [`ShannonC7/MinrankLower.lean`](../../../../ShannonC7/MinrankLower.lean) universal-field $\operatorname{minrk}_{\mathbb{F}}(C_7^{\boxtimes 2}) \ge 12$),

identified **two concrete gaps** in prior work that Track 4 resolves directly:
1. **Unprobed `GQ(2,4)` flattening-rank & filtration structure:** Move 151 only ruled out $\mathrm{Sym}^4(\operatorname{col}(I - A_{G_{27}}))$ and 10 hand-crafted candidates; Opus 5.5's Lemma 4B asked whether **any** clique-fitting 4-tensor in the 567-parameter symmetric (or 3,537-parameter general) `GQ(2,4)` model achieves flattening ranks $R_i \le 8$ over $\mathbb{C}$ or $\mathbb{Q}$.
2. **Move 151 `KT-H3` rank-$>12$ blind spot & $\theta_0 \le 0.50$ truncation:** In [`kt_h3_classu_4tensor.py`](../../2027-01-02_move151-deep-reset-prior-art-invention-council/scripts/kt_h3_classu_4tensor.py#L1094-L1120), whenever $\max_m R_m > 12$ (every non-spread perturbation on $G_{27}$), Move 151 bypassed Kempf–Ness ascent completely (`f_kn = f_init`) and evaluated Gibbs dual only in the un-transformed standard basis (trivially `27.0`), while testing only $\max_m \theta_m \le 0.50$.

---

## 1. Exact Algebraic Obstructions on `GQ(2,4)` (`Theorems 4.1 – 4.4`)

Recall (`Lemma 4A`): $G_{27} = \mathrm{SRG}(27, 10, 1, 5)$ has $\lambda = 1$ and $\omega = 3$, so its clique complex is the generalized quadrangle `GQ(2,4)` with 27 points, 45 lines of size 3, and 5 lines per point. Every clique-fitting 4-tensor $T \in (\mathbb{F}^{27})^{\otimes 4}$ ($T_{v,v,v,v} \neq 0\ \forall v \in [27]$; $T_{x_0,x_1,x_2,x_3} = 0$ on non-cliques) decomposes uniquely as
$$T \;=\; D \;+\; \sum_{L \in \mathcal{L}} T_L^{\mathrm{off}}, \qquad D = \sum_{v=0}^{26} T_{v,v,v,v}\, e_v^{\otimes 4}, \qquad \operatorname{supp}(T_L^{\mathrm{off}}) \subseteq L^4 \setminus \mathrm{diag}.$$
Because $\lambda = 1$, for every line $L \in \mathcal{L}$ and every non-constant triple $q \in L^3$, the unique clique extension of $q$ in $G_{27}$ is $L$ itself. Therefore, letting $V_m := \operatorname{col}(T_{(m)}) \subseteq \mathbb{F}^{27}$ ($R_m = \dim_{\mathbb{F}} V_m$) and $W_{m,L} := V_m \cap \mathbb{F}^L$, every mixed-line column of mode $m$ satisfies
$$(T_L^{\mathrm{off}})^{(m)}(\cdot; q) \;=\; T^{(m)}(\cdot; q) \;\in\; W_{m,L} \qquad \forall m \in \{0,1,2,3\},\ \forall \text{ non-constant } q \in L^3.$$

### Theorem 4.1 — Single-Line Exact Decomposition Lemma (`proved`, all fields $\mathbb{F}$, all orders $k \ge 3$)
Let $\mathbb{F}$ be an arbitrary field, $L$ a finite set ($|L| \ge 2$), $k \ge 3$, and $W_0, \dots, W_{k-1} \subseteq \mathbb{F}^L$ arbitrary subspaces. Define $U_m := \{u \in L : e_u \in W_m\}$ and $U_{-m} := \bigcap_{j \neq m} U_j$. Let $\mathcal{M}(W_0, \dots, W_{k-1})$ be the space of off-diagonal $k$-tensors $T \in (\mathbb{F}^L)^{\otimes k}$ ($T_{u,\dots,u} = 0\ \forall u \in L$) such that for every mode $m \in \{0,\dots,k-1\}$ and every non-constant $(k-1)$-tuple $q \in L^{k-1}$, the mode-$m$ column $T^{(m)}(\cdot; q)$ lies in $W_m$. Then:
$$\mathcal{M}(W_0, \dots, W_{k-1}) \;=\; \big(W_0 \otimes \cdots \otimes W_{k-1}\big)^{\mathrm{off}} \;+\; \mathcal{E}(W_0, \dots, W_{k-1}),$$
where $\mathcal{E} := \operatorname{span}\{ e^{(m)}_x \otimes e^{(-m)}_u : m \in \{0,\dots,k-1\},\ u \in U_{-m},\ x \in L \setminus \{u\} \}$ (putting $e_x$ in mode $m$ and $e_u$ in the other $k-1$ modes). Moreover, when $W_0 = \cdots = W_{k-1} = W$ and $T$ is symmetric, the decomposition holds symmetrically with $S \in (W^{\otimes k})^{\mathfrak{S}_k}$ and symmetric star tensors $\sum_{u \in U} \sum_{x \neq u} \alpha_{u,x} \operatorname{Sym}(e_x \otimes e_u^{\otimes(k-1)})$.

**Proof (10 lines, zero casework, zero characteristic restriction).**
The inclusion $\supseteq$ is immediate: every $(S)^{\mathrm{off}}$ with $S \in \bigotimes_m W_m$ has all mixed columns in $W_m$, and for $u \in U_{-m}$, $x \neq u$, the star tensor $e^{(m)}_x \otimes e^{(-m)}_u$ has zero mixed columns in mode $m$ (its only nonzero column in mode $m$ is at the diagonal tuple $(u,\dots,u)$) and column $e_u \in W_j$ on mixed tuples in every mode $j \neq m$.

For $\subseteq$, let $T \in \mathcal{M}$. We seek $E \in \mathcal{E}$ and diagonal scalars $d_u \in \mathbb{F}$ ($u \in L$) such that $S := T - E + \sum_{u \in L} d_u e_u^{\otimes k} \in \bigotimes_{m=0}^{k-1} W_m$. Since all mixed columns of $T$, $E$, and $\sum_u d_u e_u^{\otimes k}$ already lie in $W_m$, we have $S \in \bigotimes_m W_m$ iff every diagonal column $S^{(m)}(\cdot; u,\dots,u) \in W_m$. Let $t^{(m)}_u := \sum_{x \neq u} T^{(m)}_{x; u,\dots,u} e_x$. Whenever $u \in U_{-m}$, the free coefficients of $e^{(m)}_x \otimes e^{(-m)}_u \in \mathcal{E}$ cancel $t^{(m)}_u$ completely. It remains to exhibit, for each $u \in L$, a single scalar $d_u \in \mathbb{F}$ such that
$$\eta\big(t^{(m)}_u + d_u e_u\big) \;=\; 0 \qquad \forall m \text{ with } u \notin U_{-m},\ \forall \eta \in W_m^\perp.$$
For any distinct modes $m \neq j$ and any $\eta \in W_m^\perp$, $\xi \in W_j^\perp$, evaluate the 2-mode contraction
$$Q(\eta, \xi) \;:=\; \sum_{x, y \in L} \eta(e_x)\,\xi(e_y)\, T^{(m, j)}_{x, y;\, u,\dots,u}$$
in both orders (using $k \ge 3$, so fixing $k-2 \ge 1$ remaining modes at $u$ makes the $(k-1)$-tuple $(y, u,\dots,u)$ mixed whenever $y \neq u$, and $(x, u,\dots,u)$ mixed whenever $x \neq u$, plus $T_{u,\dots,u} = 0$):
- Summing $x$ first kills all $y \neq u$ (since $T^{(m)}(\cdot; y,u,\dots,u) \in W_m$), leaving $\xi(e_u)\,\eta(t^{(m)}_u)$.
- Summing $y$ first kills all $x \neq u$ (since $T^{(j)}(\cdot; x,u,\dots,u) \in W_j$), leaving $\eta(e_u)\,\xi(t^{(j)}_u)$.

Hence the fundamental bilinear identity holds unconditionally:
$$\xi(e_u)\,\eta(t^{(m)}_u) \;=\; \eta(e_u)\,\xi(t^{(j)}_u) \qquad (\forall m \neq j,\ \forall \eta \in W_m^\perp,\ \forall \xi \in W_j^\perp). \tag{$\star$}$$
Fix $u \in L$. If $u \in \bigcap_m U_m$, then $u \in U_{-m}$ for all $m$ and there is nothing to check. Otherwise pick one mode $j_0$ with $u \notin U_{j_0}$ and $\xi_0 \in W_{j_0}^\perp$ with $\xi_0(e_u) = 1$, and set $d_u := -\xi_0(t^{(j_0)}_u)$.
- For every $m \neq j_0$ and $\eta \in W_m^\perp$, ($\star$) with $(j_0, \xi_0)$ immediately gives $\eta(t^{(m)}_u) = \eta(e_u)\xi_0(t^{(j_0)}_u) = -d_u \eta(e_u)$.
- For $m = j_0$, the condition is only needed if $u \notin U_{-j_0}$, in which case there exists a second mode $j_1 \neq j_0$ with $u \notin U_{j_1}$ and $\xi_1 \in W_{j_1}^\perp$ with $\xi_1(e_u) = 1$. By the previous bullet at $m = j_1$, $\xi_1(t^{(j_1)}_u) = -d_u$; applying ($\star$) to $(j_0, j_1, \eta, \xi_1)$ yields $\eta(t^{(j_0)}_u) = \eta(e_u)\xi_1(t^{(j_1)}_u) = -d_u \eta(e_u)$.

Thus $S \in \bigotimes_m W_m$, proving $T = S^{\mathrm{off}} + E$. $\blacksquare$

*(Independent exact computational verification: [`t4_single_line_lemma_check.py`](../scripts/t4_single_line_lemma_check.py) $\to$ [`t4_single_line_lemma_check.json`](../data/t4_single_line_lemma_check.json) verified `0` failures across all `3,876` unordered quadruples of subspaces over $\mathbb{F}_2$ and `2,380` representative quadruples + all symmetric subspaces over $\mathbb{F}_3, \mathbb{F}_5$ for $k=4$; [`t4_theorems_42_43_44_verify.py`](../scripts/t4_theorems_42_43_44_verify.py) $\to$ [`t4_theorems_42_43_44_verify.json`](../data/t4_theorems_42_43_44_verify.json) verified `0` failures across all `816` triples over $\mathbb{F}_2$ and all `4,060` triples over $\mathbb{F}_3$ for $k=3$.)*

---

### Theorem 4.2 — Universal Flattening-Rank Wall & Spread Rigidity on $G_{27}$ (`proved` + `computer-assisted (exact)`)
Let $\mathbb{F}$ be **any** field (characteristic $0$ or $p > 0$) and let $T \in (\mathbb{F}^{27})^{\otimes 4}$ be **any** clique-fitting 4-tensor on $G_{27}$ (symmetric or non-symmetric), with flattening ranks $R_m = \dim_{\mathbb{F}} V_m$ ($m = 0,1,2,3$). Then:
1. **(Refutation of Lemma 4B shortcut):** $R_0 + R_1 + R_2 + R_3 \ge 36$, hence $\max_{0 \le m \le 3} R_m \ge 9$ (and $R \ge 9$ for every symmetric $T$). Moreover, **at most one** mode $m$ can satisfy $R_m \le 8$.
2. **(Exact Spread Rigidity at 36):** $R_0 + R_1 + R_2 + R_3 = 36$ (equivalently $R_0 = R_1 = R_2 = R_3 = 9$) holds **if and only if** $T \simeq_{\mathrm{GL}_{27}(\mathbb{F})^4} \langle 9 \rangle_4$ (supported on a 9-line spread $\mathcal{S}$ of `GQ(2,4)`, with $F^\theta(T) = 9$ for all $\theta \in \Delta_3$).
3. **(Exact Central-Bulk $\Delta_3$ Threshold):** For **every** $\theta \in \Delta_3$ with
   $$\max_{0 \le m \le 3} \theta_m \;\le\; \frac{\log 3}{\log(9/2)} \;=\; \mathbf{0.7304227103\ldots}$$
   (unconditionally using only $\alpha(G_{27}) = 6$; tightened to $\frac{\log(25/9)}{\log(25/7)} = \mathbf{0.8025756444\ldots}$ if $\operatorname{minrk}_{\mathbb{C}}(G_{27}) = 7$), **every** clique-fitting 4-tensor $T$ on $G_{27}$ satisfies
   $$\prod_{m=0}^3 R_m(T)^{\theta_m} \;\ge\; \mathbf{9},$$
   with equality only when $T \simeq_{\mathrm{GL}_{27}^4} \langle 9 \rangle_4$.

**Proof.**
Apply Theorem 4.1 on each of the 45 lines $L \in \mathcal{L}$ of `GQ(2,4)` with $W_{m,L} = V_m \cap \mathbb{F}^L$: $T_L^{\mathrm{off}} = (S_L)^{\mathrm{off}} + E_L$ where $S_L \in \bigotimes_{m=0}^3 W_{m,L}$ and $E_L$ uses only star tensors at $u \in L \cap U_{-m}$ ($U_m := \{v \in [27] : e_v \in V_m\}$, $U_{-m} := \bigcap_{j \neq m} U_j$). For every vertex $v \in [27]$ and mode $m \in \{0,1,2,3\}$, the diagonal column $T^{(m)}(\cdot; v,v,v) \in V_m$ expands as
$$T^{(m)}(\cdot; v,v,v) \;=\; \left(T_{v,v,v,v} - \sum_{L \ni v} (S_L)_{v,v,v,v}\right) e_v \;+\; \sum_{L \ni v} (S_L)^{(m)}(\cdot; v,v,v) \;+\; \sum_{L \ni v} (E_L)^{(m)}(\cdot; v,v,v).$$
Each $(S_L)^{(m)}(\cdot; v,v,v) \in W_{m,L} \subseteq V_m$. Meanwhile, a star tensor $e^{(j)}_x \otimes e^{(-j)}_u$ ($x \neq u$) has nonzero mode-$m$ column at $(v,v,v)$ iff $j = m$ and $u = v$. Thus whenever $v \notin U_{-m}$, the third sum vanishes, forcing $(T_{v,v,v,v} - \sum_{L \ni v} (S_L)_{v,v,v,v}) e_v \in V_m$.

Partition $[27] = A \sqcup B$ where $A := \{v : \sum_{L \ni v} (S_L)_{v,v,v,v} \neq 0\}$ and $B := [27] \setminus A$.
- For every $v \in B$, $T_{v,v,v,v} - \sum_{L \ni v} (S_L)_{v,v,v,v} = T_{v,v,v,v} \neq 0$, so for every $m \in \{0,1,2,3\}$ either $v \in U_m$ or $v \in U_{-m}$. Hence at most ONE mode $m$ can omit $v$ from $U_m$. Partition $B = B_{\mathrm{all}} \sqcup B_0 \sqcup B_1 \sqcup B_2 \sqcup B_3$ where $B_m := \{v \in B : v \notin U_m,\ v \in U_{-m}\}$, so $|B \cap U_m| = |B| - |B_m|$ and $\sum_{m=0}^3 |B_m| \le |B|$.
- For every $v \in A$, there exists $L \ni v$ with $(S_L)_{v,v,v,v} \neq 0$, hence for every mode $m$ there exists $w \in W_{m,L}$ with $w_v \neq 0$.

Fix mode $m$. In $V_m$, extend the linearly independent set $E_m^{(B)} := \{e_v : v \in B \cap U_m\}$ (size $b - b_m$, where $b := |B|$, $b_m := |B_m|$) by $k_m$ line-supported vectors $\mathcal{W}_m \subseteq \bigcup_L (W_{m,L} \setminus \{0\})$ to a basis of $V_{m,0} := \operatorname{span}(E_m^{(B)} \cup \bigcup_L W_{m,L}) \subseteq V_m$. Let $S_m := \bigcup_{w \in \mathcal{W}_m} \operatorname{supp}(w)$. Since every $w \in \mathcal{W}_m$ is supported on a 3-point line, $|S_m| \le 3 k_m$. Because every vector in $E_m^{(B)}$ vanishes on $A$, we have $A \subseteq S_m$, whence $3 k_m \ge |A| = 27 - b$ and
$$R_m \;\ge\; (b - b_m) + k_m \;\ge\; b - b_m + \frac{27 - b}{3} \;=\; 9 + \frac{2}{3} b - b_m. \tag{1}$$
Summing (1) over $m = 0,1,2,3$ and using $\sum_m b_m \le b$ yields
$$\sum_{m=0}^3 R_m \;\ge\; 36 + \frac{8}{3} b - \sum_{m=0}^3 b_m \;\ge\; 36 + \frac{5}{3} b \;\ge\; 36.$$
Ordering $b_0 \ge b_1 \ge b_2 \ge b_3$, we have $b_m \le b/2$ for $m \in \{1,2,3\}$, so (1) gives $R_m \ge 9 + \frac{2}{3} b - \frac{1}{2} b = 9 + \frac{b}{6} \ge 9$ for all $m \in \{1,2,3\}$; hence at most one mode can satisfy $R_m < 9$.

For **Equality Rigidity (2)**: $\sum_m R_m = 36$ forces $b = 0$ ($A = [27]$), $R_m = k_m = 9$, and $\sum_{w \in \mathcal{W}_m} |\operatorname{supp}(w)| = 27$ for every $m$. Hence the 9 lines supporting $\mathcal{W}_m$ are pairwise disjoint — a 9-line spread $\mathcal{S}_m$ of `GQ(2,4)` — and every $w \in \mathcal{W}_m$ has full support size 3 on its line. Any linear combination of $c \ge 1$ vectors of $\mathcal{W}_m$ has support size $3c$, so no nonzero vector of $V_m = \operatorname{span}(\mathcal{W}_m)$ can be supported on any non-spread line $L' \notin \mathcal{S}_m$; i.e., $W_{m,L'} = \{0\}\ \forall L' \notin \mathcal{S}_m$, and $U_m = \emptyset$ ($\implies E_L = 0\ \forall L$). Thus $S_L \neq 0$ only on $L \in \bigcap_{m=0}^3 \mathcal{S}_m$. Covering all 27 vertices of $A = [27]$ forces $\mathcal{S}_0 = \mathcal{S}_1 = \mathcal{S}_2 = \mathcal{S}_3 =: \mathcal{S}$, and each $S_L$ is rank-1 in $\bigotimes_m \mathbb{F} w_{m,L}$, so $T \simeq_{\mathrm{GL}_{27}(\mathbb{F})^4} \langle 9 \rangle_4$.

For the **Exact Threshold (3)**: Let $B'_m := B_m \setminus S_m$. Both $E_m^{(B)}$ and $\mathcal{W}_m$ vanish identically on $B'_m$, so $V_{m,0} \subseteq \ker(\pi_{B'_m} : V_m \to \mathbb{F}^{B'_m})$. Meanwhile, the diagonal columns $\{T^{(m)}(\cdot; v,v,v) : v \in B'_m\} \subseteq V_m$ project via $\pi_{B'_m}$ to a Haemers fitting matrix of the induced subgraph $G_{27}[B'_m]$. Therefore
$$R_m \;\ge\; (b - b_m) + k_m + \operatorname{minrk}_{\mathbb{F}}\!\big(G_{27}[B'_m]\big) \;\ge\; (b - b_m) + k_m + \alpha_{\min}(|B'_m|), \tag{2}$$
where $|B'_m| \ge b_m - \max(0, 3k_m - (27-b))$ and $\alpha_{\min}(s) := \min_{|X|=s} \alpha(G_{27}[X])$. Exact HiGHS 0-1 integer programming ([`t4_exact_combinatorial_tightening.py`](../scripts/t4_exact_combinatorial_tightening.py) $\to$ [`t4_exact_combinatorial_tightening.json`](../data/t4_exact_combinatorial_tightening.json)) certifies the exact maximum subset sizes $\max\{|X| : \alpha(G_{27}[X]) \le t\}$ for $t = 0..6$ as **`(0, 3, 6, 10, 15, 20, 27)`**. Exhaustive enumeration over all integer tuples $(b, b_0, b_1, b_2, b_3)$ with $\sum b_m \le b \le 27$ ([`t4_theorems_42_43_44_verify.py`](../scripts/t4_theorems_42_43_44_verify.py)) proves that the smallest $\max_m \theta_m$ allowing $\prod_m R_m^{\theta_m} < 9$ under (2) occurs at $b = b_0 = 27, k_0 = 0, R = (6, 27, 27, 27)$, giving $\theta_{\mathrm{crit}} = \log(27/9)/\log(27/6) = \log(3)/\log(9/2) = 0.7304227103$ unconditionally (and at $b = b_0 = 24, k_0 = 1, R = (7, 25, 25, 25)$, giving $\log(25/9)/\log(25/7) = 0.8025756444$ if $\operatorname{minrk}_{\mathbb{C}}(G_{27}) = 7$). $\blacksquare$

| $t$ | Exact $\max\{\|X\| : \alpha(G_{27}[X]) \le t\}$ (`computer-assisted (exact)`) | Forced $\alpha_{\min}(m)$ jump | Consequence for $k_0 + \alpha_{\min}(27 - 3k_0)$ |
|---:|---:|---|---|
| 1 | `3` (216 2-IS cuts) | $m \in [1, 3] \Rightarrow \alpha \ge 1$ | $k_0 = 8 \Rightarrow 8 + 1 = 9$ |
| 2 | `6` (720 3-IS cuts) | $m \in [4, 6] \Rightarrow \alpha \ge 2$ | $k_0 = 7 \Rightarrow 7 + 2 = 9$ |
| 3 | `10` (1,080 4-IS cuts) | $m \in [7, 10] \Rightarrow \alpha \ge 3$ | $k_0 = 6 \Rightarrow 6 + 3 = 9$ |
| 4 | `15` (648 5-IS cuts) | $m \in [11, 15] \Rightarrow \alpha \ge 4$ | $k_0 = 5 \Rightarrow 5 + 4 = 9$, $k_0 = 4 \Rightarrow 4 + 4 = 8$ |
| 5 | `20` (72 6-IS cuts) | $m \in [16, 20] \Rightarrow \alpha \ge 5$ | $k_0 = 3 \Rightarrow 3 + 5 = 8$ |
| 6 | `27` | $m \in [21, 27] \Rightarrow \alpha = 6$ | $k_0 = 2 \Rightarrow 8$, $k_0 = 1 \Rightarrow 7$, $k_0 = 0 \Rightarrow 6$ |

---

### Theorems 4.3 & 4.4 — Complete Closure of Common-Flag 2-Step Filtrations at $\theta_{\mathrm{unif}}$ (`proved`)

A common-flag 2-step filtration $0 \subset U_0 \subset U_1 \subseteq \mathbb{C}^{27}$ ($\dim U_0 = r \ge 1$, $\dim U_1 = R = r + s$, $s \ge 1$) with degree cap $d \in \{1, 2, 3\}$ (meaning every entry of $g \cdot T$ in a flag-adapted basis has at most $d$ indices in $U_1 / U_0$) gives the Strassen–Gibbs support functional bound at $\theta_{\mathrm{unif}} = (1/4, 1/4, 1/4, 1/4)$:
$$\zeta^{\theta_{\mathrm{unif}}}(r, s; d) \;=\; \max_{p \in [0, d/4]} 2^{\,h_2(p) + (1-p)\log_2 r + p \log_2 s}.$$
For any non-spread clique-fitting 4-tensor $T$ on $G_{27}$ (recall any $T$ with $R \le 9$ is $\langle 9 \rangle_4$ by Theorem 4.2, giving $F^{\theta_{\mathrm{unif}}} = 9$), we have **$R = r + s \ge 10$**.

- **Theorem 4.3 ($d = 1$, $W_4$-type filtration $T \in \sum_{|S|=3} U_0^{\otimes S} \otimes U_1^{\otimes \bar S}$ — `proved`):**
  Contracting mode 3 of $T$ against any $\eta \in U_0^\perp$ annihilates the 3 terms with mode 3 in $U_0$, yielding a clique-supported 3-tensor $S^{(\eta)} \in U_0^{\otimes 3}$. Applying **Theorem 4.1 for $k = 3$** on every line $L$ of `GQ(2,4)` shows that every vertex $v \in [27]$ with $S^{(\eta)}_{v,v,v} \neq 0$ must belong to $S_{\mathrm{cov}} := \bigcup_{b \in \mathcal{B}} \operatorname{supp}(b)$, where $\mathcal{B}$ is a line-supported basis of $U_{0,\mathrm{line}} := \operatorname{span}(\{e_u \in U_0\} \cup \bigcup_L (U_0 \cap \mathbb{C}^L)) \subseteq U_0$ of size $k = \dim U_{0,\mathrm{line}}$ ($|S_{\mathrm{cov}}| \le 3k$). Because $S_{\mathrm{cov}}$ is independent of $\eta \in U_0^\perp$, every $v \in B' := [27] \setminus S_{\mathrm{cov}}$ ($|B'| \ge 27 - 3k$) satisfies $\langle \eta, T^{(3)}(\cdot; v,v,v) \rangle = S^{(\eta)}_{v,v,v} = 0$ for all $\eta \in U_0^\perp$, hence $T^{(3)}(\cdot; v,v,v) \in U_0$. Since $U_{0,\mathrm{line}}$ vanishes on $B'$ while $\{T^{(3)}(\cdot; v,v,v) : v \in B'\}$ projects onto a Haemers fitting matrix of $G_{27}[B']$, we obtain
  $$r \;=\; \dim U_0 \;\ge\; k + \alpha_{\min}\!\big(\max(0, 27 - 3k)\big) \;\ge\; \mathbf{6} \qquad (\forall k \ge 0).$$
  Combined with $r + s \ge 10$, the exact minimum of $\zeta^{\theta_{\mathrm{unif}}}(r, s; 1)$ is attained at $(r, s, R) = (6, 4, 10)$ ($p = 1/4$):
  $$\zeta^{\theta_{\mathrm{unif}}}(r, s; 1) \;\ge\; 2^{h_2(1/4) + \frac{3}{4}\log_2 6 + \frac{1}{4}\log_2 4} \;=\; 2^{13/4} \;=\; \mathbf{9.51365692 \;>\; 9.0}. \quad \blacksquare$$

- **Theorem 4.4 ($d = 2$, $\mathrm{EPR}$-type filtration $T \in \sum_{|S|=2} U_0^{\otimes S} \otimes U_1^{\otimes \bar S}$ — `proved`):**
  Contracting modes $(2,3)$ of $T$ against any $(\eta_2, \eta_3) \in U_0^\perp \times U_0^\perp$ annihilates every term except $U_0 \otimes U_0 \otimes U_1 \otimes U_1$, producing a $27 \times 27$ matrix $M^{(\eta_2,\eta_3)} \in U_0 \otimes U_0$ of rank $\le r$. Restricted to any independent set $I$ of $G_{27}$, $M^{(\eta_2,\eta_3)}|_{I \times I}$ is diagonal (non-edges vanish in $T$), with diagonal entry $B^{(v)}(\eta_2, \eta_3)$ where $B^{(v)}_{z,w} := T_{v,v,z,w}$. Over the infinite field $\mathbb{C}$, a generic $(\eta_2,\eta_3) \in U_0^\perp \times U_0^\perp$ is nonzero on all $v \in X := \{v \in [27] : B^{(v)}|_{U_0^\perp \times U_0^\perp} \not\equiv 0\}$ simultaneously; hence $\alpha(G_{27}[X]) \le r$.
  Now let $M_{\mathrm{good}} := [27] \setminus X$. For every $v \in M_{\mathrm{good}}$, $B^{(v)}$ vanishes on $U_0^\perp \times U_0^\perp$, is supported on $N[v] \times N[v]$, and satisfies $B^{(v)}_{v,v} = T_{v,v,v,v} \neq 0$. Consider the coordinate projection $\pi_{\overline{N[v]}} : U_0 \to \mathbb{C}^{\overline{N[v]}}$, whose kernel is $U_0 \cap \mathbb{C}^{N[v]}$. If $e_v^*$ vanished on $U_0 \cap \mathbb{C}^{N[v]}$, then $e_v^*|_{U_0}$ would factor through $\pi_{\overline{N[v]}}(U_0)$, yielding a functional $\xi^*$ supported entirely on $\overline{N[v]}$ such that $\eta := e_v^* - \xi^* \in U_0^\perp$; then $0 = B^{(v)}(\eta, \eta) = B^{(v)}(e_v^*, e_v^*) = T_{v,v,v,v} \neq 0$, contradiction. Thus for every $v \in M_{\mathrm{good}}$ there exists $u^{(v)} \in U_0 \cap \mathbb{C}^{N[v]}$ with $u^{(v)}_v \neq 0$, forming a Haemers fitting matrix of $G_{27}[M_{\mathrm{good}}]$ inside $U_0$ and forcing $r = \dim U_0 \ge \alpha(G_{27}[M_{\mathrm{good}}])$. Taking any 6-vertex independent set $I$ of $G_{27}$ gives
  $$6 \;=\; |I \cap M_{\mathrm{good}}| + |I \cap X| \;\le\; \alpha(G_{27}[M_{\mathrm{good}}]) + \alpha(G_{27}[X]) \;\le\; 2r \quad \Longrightarrow \quad \mathbf{r \;\ge\; 3}.$$
  Combined with $r + s \ge 10$, the exact minimum of $\zeta^{\theta_{\mathrm{unif}}}(r, s; 2)$ is attained at $(r, s, R) = (3, 7, 10)$ ($p = 1/2$):
  $$\zeta^{\theta_{\mathrm{unif}}}(r, s; 2) \;\ge\; 2\sqrt{3 \cdot 7} \;=\; 2\sqrt{21} \;=\; \mathbf{9.16515139 \;>\; 9.0}. \quad \blacksquare$$

- **Corollary ($d = 3$, weight-$\le 3$ filtration — `proved`):**
  For $d = 3$, $r \ge 1$ and $r + s \ge 10$ already suffice with zero further lower bound on $r$: if $s \le 3r$, $\zeta = r + s \ge 10$; if $s > 3r$, the minimum occurs at $(r, s, R) = (1, 9, 10)$ ($p = 3/4$), giving
  $$\zeta^{\theta_{\mathrm{unif}}}(r, s; 3) \;\ge\; \frac{4}{3^{3/4}}\,1^{1/4}\,9^{3/4} \;=\; 4 \cdot 3^{3/4} \;=\; \mathbf{9.11802823 \;>\; 9.0}. \quad \blacksquare$$

*(All three minima independently verified in [`t4_theorems_42_43_44_verify.py`](../scripts/t4_theorems_42_43_44_verify.py) $\to$ [`t4_theorems_42_43_44_verify.json`](../data/t4_theorems_42_43_44_verify.json).)*

---

## 2. Exact Asymmetric-$\theta$ Dichotomy (`Theorem 4.5`) & Why It Does NOT Unlock $C_7^{\boxtimes 2}$

### Theorem 4.5 — Exact Haemers-Lift Corner on $G_{27}$ vs. Subadditivity/Bucket-16 Wall on $C_7$ (`proved`)
1. **(Exact Positive $G_{27} < 9$ Regime):** Define $T^{\mathrm{Haemers}}_{i,j,k,l} := (I - A_{G_{27}})_{i,j}\,\delta_{j,k}\,\delta_{j,l} \in (\mathbb{Q}^{27})^{\otimes 4}$. Then $T^{\mathrm{Haemers}}$ is clique-fitting on $G_{27}$ with exact $\mathbb{Q}$-flattening ranks $(R_0, R_1, R_2, R_3) = (7, 27, 27, 27)$, and for every $\theta \in \Delta_3$ with
   $$\theta_0 \;>\; \frac{\log 3}{\log(27/7)} \;=\; \mathbf{0.8138310583\ldots},$$
   we have the exact algebraic upper bound
   $$\Phi_\theta(G_{27}) \;\le\; F^\theta(T^{\mathrm{Haemers}}) \;=\; 7^{\theta_0} \cdot 27^{1 - \theta_0} \;<\; \mathbf{9.0}.$$
   In particular, at $\theta_* = (\frac{5}{6}, \frac{1}{18}, \frac{1}{18}, \frac{1}{18})$:
   - $\Phi_{\theta_*}(G_{27}) \le (7^5 \cdot 27)^{1/6} = (453{,}789)^{1/6} = \mathbf{8.76615194 < 9.0}$ (exact critical point confirmed to `gnorm = 2e-6` in [`t4_g27_kempf_ness_results.json`](../data/t4_g27_kempf_ness_results.json));
   - $\Phi_{\theta_*}(C_5) \ge 2.256616 > \sqrt{5}$ (Move 111 `Thm 1C`, all $\theta \in \Delta_3$);
   - $\Phi_{\theta_*}(\overline{C_7}) \ge \operatorname{minrk}_{\mathbb{C}}(\overline{C_7})^{5/6} = 3^{5/6} = \mathbf{2.49804953 > 2.109916264}$ (single-copy `W32.3` Gate-1).
2. **(Exact Quantum-Entropy Subadditivity Lower Bound & Collapse on $C_7$):** For **any** 4-tensor $T$ on any graph $G$ and any $\theta \in \Delta_3$ ordered $\theta_0 \ge \theta_1 \ge \theta_2 \ge \theta_3$, whitening mode $0$ ($\rho_0 = \frac{1}{R_0} I_{R_0}$) and applying pure-state von Neumann subadditivity $S(\rho_0) = S(\rho_{123}) \le S(\rho_1) + S(\rho_2) + S(\rho_3)$ yields
   $$F^\theta(T) \;\ge\; 2^{\theta_0 S(\rho_0) + \theta_3(S(\rho_1)+S(\rho_2)+S(\rho_3))} \;\ge\; \mathbf{R_0(T)^{\theta_0 + \theta_3}} \;\ge\; \operatorname{minrk}_{\mathbb{C}}(G)^{\theta_0 + \theta_3}.$$
   Consequently:
   - **At $m = 1$ ($C_7$, $\operatorname{minrk}_{\mathbb{C}}(C_7) = 4$):** For **every** symmetric-tail $\theta = (\theta_0, \frac{1-\theta_0}{3}, \frac{1-\theta_0}{3}, \frac{1-\theta_0}{3})$ in the **entire** Haemers-lift window $\theta_0 > 0.813831$, we have $\theta_0 + \theta_3 = \frac{1+2\theta_0}{3} > 0.875887$, forcing
     $$\Phi_\theta(C_7) \;\ge\; 4^{\frac{1+2\theta_0}{3}} \;>\; \mathbf{3.36772595 \;>\; 3.31766721 = \vartheta(C_7)}$$
     (at $\theta_*$: $4^{8/9} = \mathbf{3.42897593 > \vartheta(C_7)}$).
   - **For ALL $n \ge 1$ ($C_7^{\boxtimes n}$) via Bucket 16 ($\mathcal{H}_f^{\mathbb{C}}(C_7) = 7/2$):** Whenever $\theta_0 + \theta_3 \ge \frac{\log \vartheta(C_7)}{\log 3.5} = 0.95729353$ (i.e., symmetric-tail $\theta_0 \ge 0.93594030$),
     $$\Phi_\theta^{\mathrm{reg}}(C_7) \;\ge\; 3.5^{\theta_0 + \theta_3} \;\ge\; \vartheta(C_7).$$
   - **On $C_7^{\boxtimes 2}$:** No flattening-rank lift can beat $\vartheta(C_7)^2 = 11.006916$ for any $\theta \in \Delta_3$ since $R_m \ge \operatorname{minrk}_{\mathbb{C}}(C_7^{\boxtimes 2}) \ge 12$ ([`ShannonC7/MinrankLower.lean`](../../../../ShannonC7/MinrankLower.lean); $\ge 13$ via Bucket 16 $\mathcal{H}_f^{\mathbb{C}}(C_7) = 7/2$). At $\theta_* = (5/6, 1/18, 1/18, 1/18)$, the Haemers lift that passed $G_{27}$ yields $12^{5/6} 49^{1/6} = \mathbf{15.171099}$ (`16.217559` at `minrk=13`) $\gg 11.006916$.

**Decision implication:** Theorem 4.5 proves that the $\theta_0 > 0.813831$ pass on $G_{27}$ is a **minrank-corner artifact** ($\Phi_{(1,0,0,0)} \equiv \operatorname{minrk}_{\mathbb{C}}$) with zero sub-flattening collapse, exploiting $\operatorname{minrk}_{\mathbb{C}}(G_{27}) = 7 < 9$ while collapsing into Bucket 16 on $C_7^{\boxtimes n}$. Treating $\theta_* = (5/6, 1/18, 1/18, 1/18)$ as an unlock for Step 4 on $C_7^{\boxtimes 2}$ would game the positive control without resolving the genuine sub-flattening barrier; therefore **Step 4 remains locked**.

---

## 3. Full-$27^4$ Riemannian Kempf–Ness, Minimum-Rank Boundary & Danskin Bilevel Audit (`numerical`)

To ensure no genuine multi-step / non-Gibbs sub-flattening collapse $F^\theta(T) < 9.0$ was missed by Move 151's rank-$>12$ bypass, we ran four complementary numerical campaigns:
1. **Alternating Rank Projection (`R = 7, 8, 9`)** on both the 567-param symmetric and 3,537-param general `GQ(2,4)` models ([`t4_line_algebra_and_rank_probe.py`](../scripts/t4_line_algebra_and_rank_probe.py) $\to$ [`t4_line_algebra_probe.json`](../data/t4_line_algebra_probe.json)): confirms hard nonzero singular-value tails at $R = 7, 8$ (`rel_tail >= 0.151`, `sv[8]/sv[0] >= 0.111`), matching Theorem 4.2.
2. **Full-$27^4$ Riemannian Kempf–Ness on 19 Structured Families × 5 $\theta$-Slices (`wick`, `<= 2 CPUs`, `240.9s`)** ([`t4_g27_kempf_ness_wick.py`](../scripts/t4_g27_kempf_ness_wick.py) $\to$ [`t4_g27_kempf_ness_results.json`](../data/t4_g27_kempf_ness_results.json)):
3. **Direct Danskin-Subgradient Bilevel Optimization (`8` runs, real & complex, symmetric 567-param & non-symmetric 3,537-param)** (`wick`, [`t4_g27_kempf_ness_results.json`](../data/t4_g27_kempf_ness_results.json)):
4. **Exact Minimum-Rank Non-Spread Boundary (`R = 11..14`, `GQ(2,1)` 3×3 grids + cross-lines)** ([`t4_minrank_boundary_and_c7sq_check.py`](../scripts/t4_minrank_boundary_and_c7sq_check.py) $\to$ [`t4_minrank_boundary_and_asym.json`](../data/t4_minrank_boundary_and_asym.json)):

| Family / Run (`G_27`) | Flattening Ranks | $F_{\mathrm{KN}}$ at $\theta_{\mathrm{unif}}$ | $F_{\mathrm{KN}}$ at `(0.45,0.45,0.05,0.05)` | $F_{\mathrm{KN}}$ at `(0.70,0.10,0.10,0.10)` | $F_{\mathrm{KN}}$ at `(5/6,1/18,1/18,1/18)` | Behaviour |
|---|---:|---:|---:|---:|---:|---|
| `g27_9K3_spread` | `(9,9,9,9)` | `9.000000` | `9.000000` | `9.000000` | `9.000000` | Exact spread baseline (`Thm 4.2`) |
| `g27_9K3_epr0123` (`a = ±0.2..1.0`) | `(27,27,27,27)` | `27.000000` | `26.998466..26.999583` | `26.997286..26.998406` | `26.995179..26.998180` | **Immediately $\mathrm{SL}_{27}^4$-semistable (`cond_g <= 2.56`)!** |
| `g27_9K3_balanced_epr` (3 bipartitions) | `(27,27,27,27)` | `26.999999..27.000000` | `26.998566..26.999165` | `26.996932..26.997359` | `26.995153..26.996723` | Immediately semistable (`F = 27`) |
| `g27_9K3_W4_sym` & `chiral_i_epr` | `(27,27,27,27)` | `26.999787` / `26.999992` | `26.992054` / `26.998602` | `26.993776` / `26.996681` | `26.987234` / `26.995242` | Immediately semistable (`F = 27`) |
| `g27_45tri_w` (`w = -0.2..1.0`) & `36nonsp` | `(21,21,21,21)` | `20.999898..20.999996` | `20.971269..20.997001` | `20.984878..20.999132` | `20.958390..20.996364` | Semistable on 21D `GQ(2,4)` line space |
| `g27_9K3_plus_omega3_nonspread` (complex) | `(27,27,27,27)` | `26.221300` | `26.577714` | `26.360418` | `26.485413` | Climbing to `27` (`gnorm ~ 1e-2`) |
| `g27_haemers7_asym_ijjj` | `(7,27,27,27)` | `19.266256` | `14.707681` | `10.494887` | **`8.766152`** | Exact $7^{\theta_0} 27^{1-\theta_0}$ (`Thm 4.5`, `gnorm=2e-6`) |
| `g27_hybrid_spread_haemers` | `(27,27,27,27)` | `22.347342` | `19.818548` | `17.105771` | `16.032961` | Strictly $> 16$ everywhere |
| `spread + GQ(2,1) grid` (pos/signed/cpx) | `(11,11,11,11)` | `11.000000` | — | — | — | Exact semistable plateau `F = 11` (`gnorm=8e-7`) |
| `spread + grid + cross lines` (signed/cpx) | `(13..14)^4` | `13.000000` / `14.000000` | — | — | — | Exact semistable plateau `F = R` |
| **Danskin Bilevel (8 runs: sym/nsym, real/cpx)** | `(27,27,27,27)` | `26.68409..26.99975` | `26.98833` | `26.97814` | — | Trapped on Zariski-open semistable plateau `F = 27` (`\nabla F = 0`) |

**Key structural explanation of the numerical wall:** Even tiny non-spread perturbations of `9 K_3` (`alpha = 0.2` EPR, or linearly dependent `GQ(2,1)` 3×3 grids of rank 11) immediately enter the **Zariski-open $\mathrm{SL}_R^4$-semistable locus** where $F^\theta(T) = R$ is locally constant ($\nabla_T F^\theta \equiv 0$). Reaching $F^{\theta_{\mathrm{unif}}}(T) < 9$ requires landing on a high-codimension unstable stratum — and Theorems 4.2, 4.3, and 4.4 prove that **every** 1-step and **every** common-flag 2-step unstable stratum on $G_{27}$ still exceeds `9.0`.

---

## 4. Honest Remaining Open Slivers & Gate-9 Rigor Ledger

**What is NOT formally proved impossible (exact scope boundaries):**
1. At $\max_m \theta_m \le 0.730423$ (in particular $\theta_{\mathrm{unif}}$), we have **not** ruled out a $\ge 3$-step filtration, a distinct-flag 2-step filtration (4 different low-dim subspaces $U_{0,m}$), or a non-Gibbs genuinely quantum $F^{\theta_{\mathrm{unif}}}(T) < 9.0$ on $G_{27}$. Proving $\Phi_{\theta_{\mathrm{unif}}}(G_{27}) = 9$ unconditionally remains open, though every known 1-step, 2-step, and Move 111 Windmill mechanism is now closed.
2. Inside the narrow flattening-rank transition sliver $\theta_0 \in (0.730423, 0.813831]$ (narrowed to $(0.802576, 0.813831]$ if $\operatorname{minrk}_{\mathbb{C}}(G_{27}) = 7$), $\prod R_m^{\theta_m} < 9$ is not excluded by Theorem 4.2 alone, though no witness exists in our search.
3. Inside $\theta_0 \in (0.813831, 0.935940)$, sub-flattening collapse on $C_7^{\boxtimes 2}$ is not ruled out by subadditivity alone ($13^{8/9} = 9.776 < 11.0069$ at $\theta_*$), though no sub-flattening collapse exists on $G_{27}$ or $C_7$ to power it.

| Claim ID | Rigor Tag (Opus 5.5 Gate 9) | Exact Statement & Artifact Pointer |
|---|---|---|
| `M152.T4.1` | `proved` + `computer-assisted (exact)` | **Theorem 4.1 (Single-Line Exact Decomposition Lemma, all fields $\mathbb{F}$, $k \ge 3$):** $\mathcal{M}(W_0,\dots,W_{k-1}) = (\bigotimes_m W_m)^{\mathrm{off}} + \mathcal{E}$. Verified with `0` failures across all `3,876` $\mathbb{F}_2$ quads ($k=4$) and `4,876` $\mathbb{F}_2/\mathbb{F}_3$ triples ($k=3$) in [`t4_single_line_lemma_check.json`](../data/t4_single_line_lemma_check.json), [`t4_theorems_42_43_44_verify.json`](../data/t4_theorems_42_43_44_verify.json). |
| `M152.T4.2` | `proved` + `computer-assisted (exact)` | **Theorem 4.2 (Universal `GQ(2,4)` Flattening-Rank Wall & Rigidity — Refutes Lemma 4B):** Every clique-fitting 4-tensor on $G_{27}$ over any field $\mathbb{F}$ satisfies $\sum_m R_m \ge 36$, $\max_m R_m \ge 9$, at most one mode $< 9$, equality at $36 \iff T \simeq_{\mathrm{GL}^4} \langle 9 \rangle_4$, and $\prod_m R_m^{\theta_m} \ge 9$ for all $\max_m \theta_m \le \log(3)/\log(9/2) = 0.730423$ (`0.802576` if $\operatorname{minrk}_{\mathbb{C}}(G_{27}) = 7$). Exact `alpha_min` MILP in [`t4_exact_combinatorial_tightening.json`](../data/t4_exact_combinatorial_tightening.json). |
| `M152.T4.3` | `proved` | **Theorems 4.3 & 4.4 (All Common-Flag 2-Step Filtrations Closed $> 9.0$ at $\theta_{\mathrm{unif}}$):** Every non-spread $T$ on $G_{27}$ in $0 \subset U_0 \subset U_1$ obeys $R \ge 10$ and: $d=1 \Rightarrow r \ge 6, \zeta \ge 2^{13/4} = 9.513657$; $d=2 \Rightarrow r \ge 3, \zeta \ge 2\sqrt{21} = 9.165151$; $d=3 \Rightarrow r \ge 1, \zeta \ge 4 \cdot 3^{3/4} = 9.118028$. Verified in [`t4_theorems_42_43_44_verify.json`](../data/t4_theorems_42_43_44_verify.json). |
| `M152.T4.4` | `proved` | **Theorem 4.5 (Exact Haemers-Lift Corner & $C_7$ Subadditivity Wall):** $T^{\mathrm{Haemers}}_{i,j,k,l} = (I-A_{G_{27}})_{i,j}\delta_{j,k}\delta_{j,l}$ gives exact $\Phi_\theta(G_{27}) \le 7^{\theta_0} 27^{1-\theta_0} < 9$ for all $\theta_0 > \log(3)/\log(27/7) = 0.813831$ (`8.766152` at $\theta_* = (5/6, 1/18, 1/18, 1/18)$), while subadditivity proves $\Phi_\theta(C_7) \ge 4^{(1+2\theta_0)/3} > 3.367726 > \vartheta(C_7)$ on the entire symmetric-tail window (and $\Phi_\theta^{\mathrm{reg}}(C_7) \ge \vartheta(C_7)$ for $\theta_0 \ge 0.935940$ via Bucket 16). Checked in [`t4_minrank_boundary_and_asym.json`](../data/t4_minrank_boundary_and_asym.json), [`t4_asym_theta_gate_check.json`](../data/t4_asym_theta_gate_check.json). |
| `M152.T4.5` | `numerical` | **Full-$27^4$ Riemannian Kempf–Ness + Danskin Bilevel + `GQ(2,1)` Grid Audit:** 19 structured families × 5 $\theta$-slices (`wick`), 6 minimum-rank `R = 11..14` grid tensors, 8 Danskin bilevel runs, and alternating rank-projection (`R = 7, 8, 9`) show zero sub-flattening collapse below `9.0` for any $\max_m \theta_m \le 0.70$. Artifacts: [`t4_g27_kempf_ness_results.json`](../data/t4_g27_kempf_ness_results.json), [`t4_line_algebra_probe.json`](../data/t4_line_algebra_probe.json), [`t4_minrank_boundary_and_asym.json`](../data/t4_minrank_boundary_and_asym.json). |

### Standalone Scripts & Verified Data Index
- [`scripts/t4_line_algebra_and_rank_probe.py`](../scripts/t4_line_algebra_and_rank_probe.py) $\to$ [`data/t4_line_algebra_probe.json`](../data/t4_line_algebra_probe.json)
- [`scripts/t4_single_line_lemma_check.py`](../scripts/t4_single_line_lemma_check.py) $\to$ [`data/t4_single_line_lemma_check.json`](../data/t4_single_line_lemma_check.json)
- [`scripts/t4_exact_combinatorial_tightening.py`](../scripts/t4_exact_combinatorial_tightening.py) $\to$ [`data/t4_exact_combinatorial_tightening.json`](../data/t4_exact_combinatorial_tightening.json)
- [`scripts/t4_theorems_42_43_44_verify.py`](../scripts/t4_theorems_42_43_44_verify.py) $\to$ [`data/t4_theorems_42_43_44_verify.json`](../data/t4_theorems_42_43_44_verify.json)
- [`scripts/t4_g27_kempf_ness_wick.py`](../scripts/t4_g27_kempf_ness_wick.py) $\to$ [`data/t4_g27_kempf_ness_results.json`](../data/t4_g27_kempf_ness_results.json)
- [`scripts/t4_asym_theta_gate_check.py`](../scripts/t4_asym_theta_gate_check.py) $\to$ [`data/t4_asym_theta_gate_check.json`](../data/t4_asym_theta_gate_check.json)
- [`scripts/t4_minrank_boundary_and_c7sq_check.py`](../scripts/t4_minrank_boundary_and_c7sq_check.py) $\to$ [`data/t4_minrank_boundary_and_asym.json`](../data/t4_minrank_boundary_and_asym.json)

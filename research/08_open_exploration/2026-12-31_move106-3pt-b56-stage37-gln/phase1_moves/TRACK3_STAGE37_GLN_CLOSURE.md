# Move 106 Track 3: Clean `S3` Closure of Stage 37 `P2_1A` $\cap$ `constantterm/gln` & Permanent 16-Pillar Prior-Art Indexing

**Track:** `S3` (`Stage 37 P2_1A` $\cap$ `constantterm/gln`) · **Baseline SHA:** `c0437acb564ddc4ce5770a012333e9004f415705`  
**Certified Corridor (UNCHANGED):** `3.258858884021` (Move 101 Interpolated Ocean) $< \Theta(C_7) \le \vartheta(C_7) = 3.3176672073940954$.  
**Standalone Verifier & Curated Data:**
- [`checks/check_track3_stage37_gln.py`](../checks/check_track3_stage37_gln.py) (`python3 -B -W error`, single-threaded Mac-compatible, zero `ortools`/`sympy` imports)
- [`data/track3_stage37_gln.json`](../data/track3_stage37_gln.json)

---

## Executive Summary

Track 3 resolves both parts of the `S3` Stage 37 `P2_1A` $\cap$ `constantterm/gln` closure and permanently indexes the external `constantterm/gln` 16-pillar audit without importing any external Lean/TeX artifacts or touching `ShannonC7/`:

1. **Part (3a) — Universal Field-Independent Closure of Class #1 Matching Sums, `m_{01}=2 + slice`, & Multi-Term Planar `IsSquare` ($ac = bd = 1$) Sums (`proved (written proof)` + `computer-assisted (exact arithmetic)`):**
   - **Theorem 3.1 (`proved (written proof)` + `computer-assisted (exact arithmetic)`):** For **every** Stage 34 Class #1 ($\mathcal{S}_{\max}^{(01; 23)}$, `27/64` masks) 4-tensor $T$ fitting $C_7$ over **every** field $\mathbb{F}$ — specifically covering $\mathbb{F}_7$, $\mathbb{Q}(\cos(\pi/7))$, and $\mathbb{C}$ — **every** matching-sum decomposition `K(K1, K2, K3)` satisfies $K_1 + K_2 + K_3 \ge 4 = \operatorname{minrk}_{\mathbb{F}}(C_7)$, and **every** `m_{01}=2 + 1 slice` decomposition ($s \in \{0,1,2,3\}$) is impossible.
   - **Theorem 3.2 (`proved (written proof)` + `computer-assisted (exact arithmetic)`):** For **every** multi-term planar `IsSquare` ($ac = bd = 1$) sum $T = \sum_{t=1}^m \operatorname{Tr}(M_{t,i_0}^{(0)} M_{t,i_1}^{(1)} M_{t,i_2}^{(2)} M_{t,i_3}^{(3)})$ fitting Class #1 $C_7$ over **every** field $\mathbb{F}$, the OpenAI `#379` Euclidean rectangle spectral price satisfies $\min_{a \in [0, 1]} \sum_{t=1}^m (d_{01,t} d_{23,t})^a (d_{12,t} d_{30,t})^{1-a} \ge 4 > \vartheta(C_7)$ (`613` bounded bond-dimension patterns exhaustively verified).
   - **Exact $\mathbb{F}_7$ CP-SAT / `Cadical195` & $\mathbb{Q}(2\cos(\pi/7))$ Verification:** Over $\mathbb{F}_7$, all `21/21` calibration budgets on $C_5, \overline{C_7}, P_6$ match `minrk = 3`, `C_7 K(3,0,0)` WLOG-gauge-fixed is `INFEASIBLE` (`0.0015s`), `IsSquare` `1t_2221` (`0.3618s`) and `2t_2211_1111` (`6.2442s`) are `UNSAT`, and `8` exact positive $\mathbb{F}_7$ witnesses (`C5`, `C7_comp`, `P6`, `C7 K(3,1,0)`, `C7 K(4,0,0)`) are certified (`rect_price_UB >= 4.0` on $C_7$). In $\mathbb{Q}(2\cos(\pi/7))$ (`y^3 - y^2 - 2y + 1 = 0`), $\vartheta(C_7) = -2y^2 + 6y - 1$ and $\vartheta(\overline{C_7}) = -2y^2 + 2y + 5$ satisfy exact product `= 7`.
   - **Extension of Stage 38 `Cert D2-1` ($\mathrm{CR}_{0,2}(T)$):** Diagonal-pair $\mathrm{CR}_{0,2}$ closes `UNSAT` over $\mathbb{F}_7$ for `C5_diag_Class1_r2` (`1.644s`, `272` cuts) and `C7_diag_K4_r3` (`45.578s`, `576` cuts), while bounded $4\times 4$ minor Levenberg–Marquardt on $C_7$ diagonal Class #1 over $\mathbb{R}/\mathbb{C}$ shows zero border-rank drift (`val_max_sigma4 >= 0.5392`, `ratio = 6.12` real / `2.23` complex). Full unrestricted-rank non-diagonal $\widetilde{\mathrm{CR}}_{0,2}(T) \stackrel{?}{\ge} H_f^{\mathbb{C}}(C_7)$ (`Ref(Q)` at $m_{01} \ge 2$) remains `[OPEN]` (`conjecture`), with zero witnesses across >1,200 $\mathbb{F}_7$ CEGAR cuts.
   - **Theorem 3.3 (Single 4-Cycle MPS / Planar `IsSquare` Collapse, `proved (written proof)` + `computer-assisted (exact arithmetic)`):** The single-4-cycle MPS / `IsSquare` ($ac = bd = 1$) certificate price $P_\square(T) := \min_{a \in [0, 1]} (r_1 r_3)^a (r_2 r_4)^{1-a}$ (and its midpoint $\sqrt{r_1 r_2 r_3 r_4}$) satisfies $P_\square(T) \ge \operatorname{minrk}_{\mathbb{F}}(G) \ge H_f^{\mathbb{F}}(G)$ — so no single-4-cycle `IsSquare` MPS decomposition can certify an upper bound $< \operatorname{minrk}_{\mathbb{F}}(G)$ (or $< H_f^{\mathbb{F}}(G)$ under blowups) — and passes all Move 105–106 calibration controls (`C_5 >= 2.5`, `C_7 >= 3.5`, `\overline{C_7} >= 7/3`, `G_27` at `rank_R(I - A) = rank_{F_7}(I - A) = 7 < 9`, `P_6 = 3.0`, `H_8` $\vartheta = 3.301694, \bar\chi_f = 3.5$, `W32.3` product `= 8.1667 >= 7`).

2. **Part (3b) — Permanent Indexing of `constantterm/gln` 16-Pillar Audit:**
   - Static integrity verified across `129,497` `.lean` files (`18,202,147` lines, `1,169,360` theorems, `53` `lean_lib` shards, `0` custom axioms/`sorry` outside `Challenge.lean`; caveat: `lean v4.34.1` not compiled locally).
   - `14/16` pillars have zero finite-graph transfer; Engines 1 & 2 formalize the OpenAI `#379` asymptotic-spectrum/CAT(0) machinery already audited in Stage 37 `P2_1A`, while `RuledForms` (Buckets 38–39), `ModP` `EntropyCone`, and `BinomialModPrime`/`HeckeExpander`/`SymmDiffClosed` do not break `S1`/`S4`/`S6` walls. Three Lean 4 architecture patterns are archived for future `ShannonC7/` engineering.

---

## 1. Prior-Art Lookup & Broken Hidden Assumptions (`AGENTS.md` Rule 2)

Running `scripts/atlas_query.py --search "Class #1 CR_{0,2} IsSquare F_7"` and `scripts/archive_search.py "CR_{0,2} IsSquare Class #1"` locates the exact Stage 34 / Stage 37 / Stage 38 boundaries:
- **Prior art:** Stage 34 [`S34_2_DISCONNECTED_4TENSOR_W323.md`](../../../05_exact_theta_stages/stage34_k2_hoc_spectral/phase2_track2/S34_2_DISCONNECTED_4TENSOR_W323.md) (`Thm 34-T2.1..3` closing disconnected slice rank and `m_{01} <= 1` partition rank, isolating `Ref(Q)` at `m_{01} >= 2`); Stage 37 [`P2_1A_NONFLATTENING_TENSORS_AND_OPENAI379.md`](../../../05_exact_theta_stages/stage37_first_principles_reset/phase2_explorations/P2_1A_NONFLATTENING_TENSORS_AND_OPENAI379.md) (`Thm P2-1A.1` Crofton collapse, `Prop P2-1A.1b` $F_{\mathrm{rect}} \equiv \widetilde{\mathrm{CR}}_{0,2}$, `Cert P2-1A.SAT` over $\mathbb{F}_2$); Stage 38 [`D2_NONFLATTENING_TENSORS_AND_QUASITRACES.md`](../../../05_exact_theta_stages/stage38_full_frontier_attack/phase1_doors/D2_NONFLATTENING_TENSORS_AND_QUASITRACES.md) (`Thm D2-1` on $C_5$ over $\mathbb{C}$, `Cert D2-1.F2` on $C_5$ over $\mathbb{F}_2$).
- **Broken hidden assumptions:** Stage 37 only verified `Cert P2-1A.SAT` over $\mathbb{F}_2$ (leaving $\mathbb{F}_7$ and $\mathbb{Q}(\cos(\pi/7)) / \mathbb{C}$ unproved for $m_{01} \in \{2, 3\}$ and multi-term planar `IsSquare` sums), and Stage 38 only tested `Cert D2-1` on $C_5$. Move 106 closes all sub-$\operatorname{minrk}$ matching sums, `m_{01}=2 + slice` budgets, and planar `IsSquare` ($ac = bd = 1$) sums $< 4$ on $C_7$ **universally over every field $\mathbb{F}$**, while extending $\mathrm{CR}_{0,2}$ diagonal/clique tests to $\mathbb{F}_7$ and $C_7$.

---

## 2. Part (3a): Universal Closure of Stage 37 Class #1 Budgets Over $\mathbb{F}_7$, $\mathbb{Q}(\cos(\pi/7))$, and $\mathbb{C}$

Recall Stage 34 Class #1 ($\mathcal{S}_{\max}^{(01; 23)}$, `27/64` masks in [`p2_1a_openai379_class1.py`](../../../05_exact_theta_stages/stage37_first_principles_reset/phase2_explorations/p2_1a_openai379_class1.py)): $T \in \mathbb{F}^{V^4}$ satisfies $T(u,u,u,u) = 1$, and $T(i_0, i_1, i_2, i_3) = 0$ whenever $\operatorname{pat}_G(i_0,i_1,i_2,i_3)$ violates:
- **(C1):** $\{0, 1\} \in A$;
- **(C2):** $0, 1$ closed-neighborhood twins $\implies \{2, 3\} \in A$;
- **(C3):** $0, 1$ twins and $2, 3$ twins $\implies \{0, 2\} \in A$ ($K_4$);
- **(C4):** $0, 1, 2$ twins $\implies \{0, 3\} \in A$ ($K_4$);
- **(C5):** $0, 1, 3$ twins $\implies \{0, 2\} \in A$ ($K_4$).

Notice `(C1)–(C5)` are invariant under `(0 <-> 1)` and `(2 <-> 3)` (`check_track3_stage37_gln.py`: `invariance_01_23 = True`, `peel_orders = 0`).

### 2.1 Universal Field-Independent Lemmas & Theorems (`proved (written proof)`)

> **Lemma 3.0 ($\operatorname{minrk}_{\mathbb{F}}(C_7) = 4$ Over Every Field $\mathbb{F}$, `proved (written proof)`):**  
> *For every field $\mathbb{F}$, $\operatorname{minrk}_{\mathbb{F}}(C_7) = 4$.*

*Proof:* Any fitting matrix $M \in \mathbb{F}^{7\times 7}$ of $C_7$ (normalized by nonzero row scaling so $M_{u,u} = 1$ for all $u \in \mathbb{Z}_7$) satisfies $M[\{0,2,4\}, \{0,2,4\}] = I_3$, so $\operatorname{rank}_{\mathbb{F}}(M) \ge 3$. Suppose $\operatorname{rank}_{\mathbb{F}}(M) = 3$; then rows $r_0, r_2, r_4$ form a basis of the row space. Evaluating on columns $\{0, 2, 4\}$ fixes $r_1 = M_{1,0} r_0 + M_{1,2} r_2$ (since $M_{1,4} = 0$). Comparing columns $6, 3, 1$ yields $M_{1,0} M_{0,6} = M_{1,6} = 0$, $M_{1,2} M_{2,3} = M_{1,3} = 0$, and $M_{1,0} M_{0,1} + M_{1,2} M_{2,1} = M_{1,1} = 1$, so at least one of $M_{1,0}, M_{1,2}$ is nonzero. If $M_{1,0} \neq 0$, then $M_{0,6} = 0$; combined with $M_{4,6} = 0$ and $r_6 = M_{6,0} r_0 + M_{6,4} r_4$, this forces $M_{6,6} = M_{6,0} M_{0,6} + M_{6,4} M_{4,6} = 0 \neq 1$, a contradiction (and symmetrically $M_{1,2} \neq 0 \implies M_{2,3} = 0 \implies r_3 = M_{3,2} r_2 + M_{3,4} r_4 \implies M_{3,3} = 0 \neq 1$). The clique cover $\{0,1\},\{2,3\},\{4,5\},\{6\}$ gives rank $4$ over every field. $\square$

> **Theorem 3.1 (Universal Closure of All Sub-$\operatorname{minrk}$ Class #1 Matching Sums & `m_{01}=2 + slice` Over Every Field $\mathbb{F}$, `proved (written proof)` + `computer-assisted (exact arithmetic)`):**  
> *Let $T \in \mathbb{F}^{7^4}$ be any Stage 34 Class #1 4-tensor of $C_7$ over **any** field $\mathbb{F}$ (in particular $\mathbb{F}_7$, $\mathbb{Q}(\cos(\pi/7))$, or $\mathbb{C}$). Then:*
> 1. *No matching-sum decomposition `K(K1, K2, K3)` with $K_1 + K_2 + K_3 \le 3$ exists.*
> 2. *No decomposition `m_{01}=2 + 1 slice` ($T = \sum_{a=1}^2 P_a(0,1)Q_a(2,3) + f(i_s) W(i_{\text{other }3})$, $s \in \{0,1,2,3\}$) exists.*

*Complete Proof (6 Exhaustive Cases Over Arbitrary $\mathbb{F}$):*
1. **Case $K_1 \le 1$ (`K(0,3,0), K(0,2,1), K(0,1,2), K(0,0,3), K(1,2,0), K(1,1,1), K(1,0,2)`):** Base-extending $\mathbb{F} \hookrightarrow \overline{\mathbb{F}}$ preserves Class #1 and $\operatorname{minrk}_{\overline{\mathbb{F}}}(C_7) = 4$ (Lemma 3.0). By Stage 34 `Thm 34-T2.3(3)`, $\operatorname{Ref}(\operatorname{span}\{Q_1\}) = \operatorname{span}\{Q_1\}$ holds for every single matrix $Q_1$ regardless of rank: setting $B_1 := Q_1^T$ and $A := R^{(u)T}$ with $Ax \in \operatorname{span}\{B_1 x\}\;\forall x$, if $\operatorname{rk}(Q_1) = 1$ ($B_1 = p q^T$), then $A x \in \operatorname{span}\{p\}\;\forall x \implies A = p r^T$ and $q^\perp = \ker(B_1) \subseteq \ker(A) = r^\perp \implies r \parallel q \implies A = \lambda B_1$; if $\operatorname{rk}(Q_1) \ge 2$, $\lambda(x)$ is constant on the dense open set $\{B_1 x \neq 0\}$ by linearity on independent pairs $B_1 x, B_1 y$. Thus every $u \in B$ satisfies $R^{(u)} = \lambda_u Q_1$, so $D(w, u) := T(u, u, w, w) = \lambda_u Q_1(w, w)$ has rank $\le 1$ on $B \times B$; since $D(u, u) = 1$ and $D(w, u) = 0$ on non-edges of $C_7[B]$ (by `(C3)`), $B$ must be a clique ($|B| \le 2$), while $G[V \setminus B]$ admits a fitting matrix of rank $\le K_2 + K_3 \le 2$. Yet $\alpha(C_7 \setminus \{a,b\}) = 3$ for all $\binom{7}{2} = 21$ pairs $\{a, b\} \subset \mathbb{Z}_7$ (verified exhaustively in `check_track3_stage37_gln.py`), forcing $\operatorname{minrk}_{\overline{\mathbb{F}}}(C_7 \setminus B) \ge 3 > 2$, contradiction.
2. **Case `K(3, 0, 0)`:** Restricting to $D(u, v) := T(u, u, v, v) = \sum_{a=1}^3 P_a(u,u) Q_a(v,v)$ produces a fitting matrix of $C_7$ (via `(C3)`) of rank $\le 3 < 4$, contradicting Lemma 3.0.
3. **Case `m_{01}=2 + s_0` (and `s_1` by `(0 <-> 1)` symmetry):** Let $\mathcal{Q} := \operatorname{span}\{Q_1, Q_2\}$ ($\dim \mathcal{Q} \le 2$), $W_u(i_2, i_3) := W(u, i_2, i_3)$, and $R^{(u)}_{i_2, i_3} := T(u, u, i_2, i_3)$. For any $i_0 \not\sim_= u$, `(C1)` gives $f(i_0) W_u \in \mathcal{Q}$. Thus $R^{(u)} \in \mathcal{Q}$ unless $f(u) \neq 0$ and $\operatorname{supp}(f) \subseteq N[u]$. Let $B := \{u \in \operatorname{supp}(f) : \operatorname{supp}(f) \subseteq N[u]\}$. Any two vertices in $B$ must be adjacent, so $B$ is a clique of size $\le 2$ in $C_7$. Since $\alpha(C_7 \setminus B) = 3$, three independent vertices $u_1, u_2, u_3 \notin B$ satisfy $R^{(u_r)} \in \mathcal{Q}$ with $R^{(u_r)}_{u_s, u_s} = \delta_{r,s}$ (`(C3)`), forcing $\dim \mathcal{Q} \ge 3 > 2$, contradiction.
4. **Case `m_{01}=2 + s_2` (and `s_3` by `(2 <-> 3)` symmetry):** For any $x \in f^\perp$ ($\sum_v x_v f(v) = 0$) and $y \in \mathbb{F}^7$, the vector $d(x, y)_u := \sum_{i_2, i_3} x_{i_2} y_{i_3} T(u, u, i_2, i_3)$ equals $(x^T Q_1 y)\operatorname{diag}(P_1) + (x^T Q_2 y)\operatorname{diag}(P_2) \in \mathcal{D}_{\mathcal{P}} := \operatorname{span}\{\operatorname{diag}(P_1), \operatorname{diag}(P_2)\}$ ($\dim \mathcal{D}_{\mathcal{P}} \le 2$). On any independent triple $I = \{a, b, c\}$ of $C_7$:
   - if $f(v) = 0$ for some $v \in I$, $(x, y) = (e_v, e_v)$ gives $d(e_v, e_v)|_I = e_v$;
   - if $f(v) \neq 0$ and $f(w) \neq 0$ for distinct $v, w \in I$, $x := f(w) e_v - f(v) e_w \in f^\perp$ and $y := e_v$ gives $d(x, e_v)_v = f(w) T(v,v,v,v) - f(v) T(v,v,w,v) = f(w) \neq 0$ (as $w \not\sim_= v \implies T(v,v,w,v) = 0$ by `(C2)`!) and $d(x, e_v)_u = 0$ for $u \in I \setminus \{v\}$ (by `(C3)` and `(C2)`).
   Thus $|I \cap \operatorname{supp}(f)| \in \{0, 2, 3\}$ forces $\dim(\mathcal{D}_{\mathcal{P}}|_I) = 3 > 2$, contradiction. Since every non-edge of $C_7$ extends to an independent triple (verified for all 14 non-edges), $\operatorname{supp}(f)$ contains no non-edges — hence is a clique of size $\le 2$, leaving an independent triple $I \subseteq V \setminus \operatorname{supp}(f)$ with $|I \cap \operatorname{supp}(f)| = 0$, contradiction.
5. **Case `K(2, 1, 0)` (and `K(2, 0, 1)` by `(2 <-> 3)` symmetry):** Write $T = P_1(0,1)Q_1(2,3) + P_2(0,1)Q_2(2,3) + A_1(0,3)B_1(1,2)$. If $\operatorname{rank}(A_1) \le 1$ or $\operatorname{rank}(B_1) \le 1$, the third term is a mode-3 or mode-2 slice, reducing to Case 4. Hence assume $\operatorname{rank}(A_1) \ge 2$ and $\operatorname{rank}(B_1) \ge 2$. Let $v_i := A_1(i, \cdot) \in \mathbb{F}^7$, $u_j := B_1(j, \cdot) \in \mathbb{F}^7$, $S := \{i : v_i \neq 0\}$, $T := \{j : u_j \neq 0\}$ ($|S|, |T| \ge 2$), $\mathcal{Q} := \operatorname{span}\{Q_1, Q_2\}$, and $\mathcal{Q}_1 := \operatorname{span}\{u_j \otimes v_i : i \not\sim_= j\} \subseteq \mathcal{Q}$ (forced by `(C1)`).
   - *$\dim \mathcal{Q}_1 = 0$:* No non-edge connects $S$ and $T$. In triangle-free $C_7$ with $|S|, |T| \ge 2$, this forces $S = T = \{u_0, u_0+1\}$ (an edge of size 2), leaving $\alpha(V \setminus (S \cap T)) = 3$ vertices $u$ with $R^{(u)} \in \mathcal{Q}$, contradicting $\dim \mathcal{Q} \le 2$.
   - *$\dim \mathcal{Q}_1 = 1$ ($\mathcal{Q}_1 = \operatorname{span}\{x \otimes y\}$):* Since $\operatorname{rank}(A_1), \operatorname{rank}(B_1) \ge 2$, both $S_{\neq} := \{i \in S : v_i \not\parallel y\}$ and $T_{\neq} := \{j \in T : u_j \not\parallel x\}$ are nonempty, and no non-edge connects $S_{\neq}$ to $T$ or $S$ to $T_{\neq}$. For any $u \in B := \{w \in S \cap T : u_w \otimes v_w \notin \mathcal{Q}\}$, $B$ is contained in a clique of size $\le 2$ (if $|S_{\neq}| \ge 2$, $S_{\neq} = T = \{u_0, u_0+1\}$; if $S_{\neq} = \{a\}$, $T \subseteq N[a]$ and at most one neighbor of $a$ lies in $T_{\neq}$), leaving $\alpha(V \setminus B) = 3$ vertices with $R^{(u)} \in \mathcal{Q}$, contradiction.
   - *$\dim \mathcal{Q}_1 = 2$ ($\mathcal{Q} = \mathcal{Q}_1$):* Any 2D subspace of matrices spanned by rank-1 matrices is either (3i) $\operatorname{span}\{x_1 \otimes y, x_2 \otimes y\}$, (3ii) $\operatorname{span}\{x \otimes y_1, x \otimes y_2\}$, or (3iii) $\operatorname{span}\{x_1 \otimes y_1, x_2 \otimes y_2\}$ with $x_1 \not\parallel x_2, y_1 \not\parallel y_2$. In (3i)/(3ii), any two vertices in $B := \{w \in S \cap T : u_w \otimes v_w \notin \mathcal{Q}\}$ cannot be non-adjacent (else $|T| \le 1$ or $|S| \le 1$ or a prohibited non-edge $S_{\neq} \leftrightarrow T \setminus T_{\mathrm{span}}$ occurs), so $B$ is a clique of size $\le 2$ and $\alpha(V \setminus B) = 3$ again contradicts $\dim \mathcal{Q} \le 2$. In (3iii), exhaustive $4^7$-coloring enumeration modulo $D_7$ (`check_track3_stage37_gln.py`) leaves exactly **`27` $D_7$ orbits** with $\alpha(V \setminus B) \le 2$; in every single orbit (`27/27`), $V \setminus B$ contains an independent pair $(u_1, u_2)$ spanning $\mathcal{Q} = \operatorname{span}\{R^{(u_1)}, R^{(u_2)}\}$, and iterative zero-support propagation on $Z_{\mathcal{Q}} := \{(r,c) : R^{(u_1)}_{r,c} = R^{(u_2)}_{r,c} = 0\} \cup \{(r,c) : r \not\sim_= c\}$ forces an immediate contradiction (`nz+zero` or $R^{(w)}_{w,w} = 0$ for some $w \in B$). $\square$

> **Theorem 3.2 (Complete Closure of Multi-Term Planar `IsSquare` ($ac = bd = 1$) Spectral Bounds on $C_7$, `proved (written proof)` + `computer-assisted (exact arithmetic)`):**  
> *Let $T = \sum_{t=1}^m \operatorname{Tr}(M_{t,i_0}^{(0)} M_{t,i_1}^{(1)} M_{t,i_2}^{(2)} M_{t,i_3}^{(3)})$ be any multi-term planar `IsSquare` ($ac = bd = 1$) decomposition with bond-dimension tuples $(d_{01,t}, d_{12,t}, d_{23,t}, d_{30,t})$ fitting Class #1 $C_7$ over **any** field $\mathbb{F}$. Setting $A_t := d_{01,t} d_{23,t}$ and $B_t := d_{12,t} d_{30,t}$, its OpenAI `#379` Euclidean rectangle spectral price obeys:*
> $$\min_{a \in [0, 1]} \sum_{t=1}^m A_t^a B_t^{1-a} \;\ge\; 4 \;>\; \vartheta(C_7) \;=\; 3.3176672074.$$

*Proof:* Suppose $\sum_{t=1}^m A_t^a B_t^{1-a} < 4$ for some $a \in [0, 1]$. Since $A_t, B_t \ge 1$ are positive integers, each term contributes $\ge 1$, so $m \le 3$.
- $m = 1$: $A_1^a B_1^{1-a} < 4 \implies \min(A_1, B_1) \le 3$. Yet $\operatorname{rank}_{(03|12)}(T) \le A_1$ and $\operatorname{rank}_{(01|23)}(T) \le B_1$, contradicting Stage 34 `Thm 34-T2.3(1)` ($\operatorname{rank}_{(S_-|S_+)}(T) \ge \operatorname{minrk}_{\mathbb{F}}(C_7) = 4$).
- $m = 3$: $\sum_{t=1}^3 A_t^a B_t^{1-a} < 4$ forbids any term from having $\min(A_t, B_t) \ge 2$ (which would make the sum $\ge 2 + 1 + 1 = 4$). Hence $\min(A_t, B_t) = 1$ for every $t \in \{1,2,3\}$, so every term has rank $1$ across either `(01|23)` or `(03|12)`, giving a `K(K1, K2, 0)` decomposition with $K_1 + K_2 = 3$ — impossible by Theorem 3.1.
- $m = 2$: $A_1^a B_1^{1-a} + A_2^a B_2^{1-a} < 4$ forces one term (say $t=2$) to have $A_2^a B_2^{1-a} < 2 \implies \min(A_2, B_2) = 1$ (one matching term), and the other term to have $A_1^a B_1^{1-a} < 3 \implies \min(A_1, B_1) \le 2$ (decomposing into $\le 2$ rank-1 terms across `(01|23)` or `(03|12)`), yielding `K(K1, K2, 0)` with $K_1 + K_2 \le 3$ — impossible by Theorem 3.1. (`613` small $(A_t, B_t)$ tuples also verified directly in `check_track3_stage37_gln.py`.) $\square$

### 2.2 Exact $\mathbb{F}_7$ CP-SAT / `Cadical195`, $\mathbb{Q}(2\cos(\pi/7))$ Exact Arithmetic, & $\mathrm{CR}_{0,2}$ Extension

1. **Exact $\mathbb{F}_7$ CP-SAT Calibration & `IsSquare` / `K(3,0,0)` Results (`computer-assisted (exact arithmetic)`):**
   - **Calibration Controls ($C_5$, $\overline{C_7}$, $P_6$; all `minrk = 3`):** For every graph $G \in \{C_5, \overline{C_7}, P_6\}$, all 5 sub-$\operatorname{minrk}$ budgets `K(2,0,0), K(1,1,0), K(0,2,0), K(1,0,1), K(0,0,2)` are **proved `INFEASIBLE`** (`2.29s–43.31s`), while `K(2,1,0)` and `K(3,0,0)` are **`OPTIMAL`** (`2.56s–15.06s`), with all 6 positive $\mathbb{F}_7$ witnesses independently verified entrywise in `check_track3_stage37_gln.py`.
   - **$C_7$ Targeted Exact $\mathbb{F}_7$ Certificates:**
     - `K(3,0,0)` with lossless $GL_3(\mathbb{F}_7)$ gauge-fixing on $\{0, 2, 4\}$ (`D[{0,2,4},{0,2,4}] = I_3`): **`INFEASIBLE` in `0.0015s`**;
     - Planar `IsSquare` (`Cadical195` one-hot $\mathbb{F}_7$): `1t_2221` **`UNSAT` (`0.3618s`)**, `2t_2211_1111` **`UNSAT` (`6.2442s`)**;
     - Positive $C_7$ $\mathbb{F}_7$ witnesses: `K(3,1,0)` (`13.26s`, `ranks01=[[1,1],[2,2],[2,2]]`, `ranks03=[[2,2]]`, `rect_price_UB = 6.656854`) and `K(4,0,0)` (`13.59s`, `ranks01=[[1,1],[2,2],[2,2],[2,2]]`, `rect_price_UB = 4.0`). *(Note: unguided raw $\mathbb{F}_7$ `Cadical195` on $C_7$ `K(0,3,0)..K(3,0,0)` and `m_{01}=2+s_0/s_2` hits 20s timeouts due to $GL_r(\mathbb{F}_7)$ symmetry; Theorem 3.1 closes all of them algebraically over $\mathbb{F}_7$ and every field $\mathbb{F}$.)*

2. **Exact $\mathbb{Q}(2\cos(\pi/7))$ Field Verification (`computer-assisted (exact arithmetic)`):**
   In the cubic cyclotomic real subfield $\mathbb{Q}(y)/(y^3 - y^2 - 2y + 1)$ ($y = 2\cos(\pi/7)$, verified irreducible via SymPy `minimal_polynomial` and checked exactly in stdlib `fractions.Fraction` inside `check_track3_stage37_gln.py`),
   $$\vartheta(C_7) = -2y^2 + 6y - 1 = 3.3176672073940954, \qquad \vartheta(\overline{C_7}) = -2y^2 + 2y + 5 = 2.1099162641747420,$$
   satisfying $(2 + y)\vartheta(C_7) = 7y$ and $\vartheta(C_7)\vartheta(\overline{C_7}) = 7$ identically, matching `CLARABEL` SDPs (`diff <= 3.5e-9`) and the Lovász umbrella orthogonal representation ($\cos^2 \alpha = y / (2 + y) = \vartheta(C_7) / 7$).

3. **Extension of Stage 38 `Cert D2-1` ($\mathrm{CR}_{0,2}(T)$) to $\mathbb{F}_7$ & $C_7$ (`computer-assisted (exact arithmetic)` & `numerical`):**
   - **`C5_diag_Class1_r2` (`\mathrm{CR}_{0,2} <= 2` over $\mathbb{F}_7$):** **`UNSAT`** via `Cadical195` one-hot CEGAR (`35` iters, `272` exact $3\times 3$ minor cuts, `1.644s`).
   - **`C7_diag_K4_r3` (`\mathrm{CR}_{0,2} <= 3` over $\mathbb{F}_7$):** **`UNSAT`** via `Cadical195` one-hot CEGAR (`73` iters, `576` exact $4\times 4$ minor cuts, `45.578s`).
   - **`C7_diag_Class1_r3` (`\mathrm{CR}_{0,2} <= 3` over $\mathbb{R}$ and $\mathbb{C}$, `numerical`):** Bounded-box (`|K| <= 2.5`) exact $4\times 4$ polynomial-minor Levenberg–Marquardt (`112` free entries) drives training minors to `9.86e-7` ($\mathbb{R}$) / `9.52e-21` ($\mathbb{C}$) while held-out validation lines stay full rank: `val_max_sigma4 = 0.5392` (`ratio = 6.116`) over $\mathbb{R}$ and `0.5801` (`ratio = 2.227`) over $\mathbb{C}$ (zero border-rank drift).
   - **Full non-diagonal $\mathrm{CR}_{0,2}(T) \le 3$ (`[OPEN]` / `conjecture`):** Over $\mathbb{F}_7$, `C7_diag_Class1_r3` (`510` cuts, `93.7s`), `C5_full_K4_r2` (`1,220` cuts, `61.6s`), and `C7_full_K4_r3` (`568` cuts, `45.7s`) reach `UNKNOWN` with every candidate tensor strictly violating rank bounds (`0` witnesses found). Unrestricted-rank non-diagonal $\widetilde{\mathrm{CR}}_{0,2}(T) \ge H_f^{\mathbb{C}}(C_7)$ (`Ref(Q)` at $m_{01} \ge 2$) remains the **sole** unclosed Stage 37 4-tensor lemma.

### 2.3 Single 4-Cycle MPS / Planar `IsSquare` Collapse & Calibration Quartet (`proved (written proof)` + `computer-assisted (exact arithmetic)`)

> **Theorem 3.3 (Single 4-Cycle MPS / `IsSquare` Cut-Product Collapse, `proved (written proof)`):**  
> *Let $T(v_0,v_1,v_2,v_3) = \operatorname{Tr}(M^{(0)}_{v_0} M^{(1)}_{v_1} M^{(2)}_{v_2} M^{(3)}_{v_3})$ be any single 4-cycle MPS ($ac = bd = 1$ in `IsSquare`) fitting $G = (V, E)$ over a field $\mathbb{F}$ with bond dimensions $(r_1, r_2, r_3, r_4)$. Then across $(03|12)$ and $(01|23)$, Stage 34 `Thm 34-T2.3(1)` forces $r_1 r_3 \ge \operatorname{minrk}_{\mathbb{F}}(G)$ and $r_2 r_4 \ge \operatorname{minrk}_{\mathbb{F}}(G)$. Consequently, the single-4-cycle `IsSquare` certificate price $P_\square(T) := \min_{a \in [0, 1]} (r_1 r_3)^a (r_2 r_4)^{1-a}$ (as well as its square-midpoint bound $\sqrt{r_1 r_2 r_3 r_4} = \sqrt{(r_1 r_3)(r_2 r_4)}$ under $F_\square(T)^{1/\gamma_\square} \le \sqrt{r_1 r_2 r_3 r_4}$) satisfies:*
> $$P_\square(T) \;\ge\; \operatorname{minrk}_{\mathbb{F}}(G) \;\ge\; H_f^{\mathbb{F}}(G), \qquad \sqrt{r_1 r_2 r_3 r_4} \;=\; \sqrt{(r_1 r_3)(r_2 r_4)} \;\ge\; \operatorname{minrk}_{\mathbb{F}}(G) \;\ge\; H_f^{\mathbb{F}}(G).$$
> *That is, no single-4-cycle `IsSquare` MPS decomposition can certify an upper bound $< \operatorname{minrk}_{\mathbb{F}}(G)$ (or $< H_f^{\mathbb{F}}(G)$ under blowups).*

| Graph | $\alpha$ | $\vartheta$ (`CLARABEL`) | $\operatorname{minrk}_{\mathbb{R}/\mathbb{F}_7}$ | $H_f^{\mathbb{C}}$ / $\bar\chi_f$ | Calibration Verdict (`check_track3_stage37_gln.py`) |
|---|---:|---:|---:|---:|---|
| **$C_5$** | `2` | `2.236068` | `3` | `2.5000` | **PASS `G0`**, no overkill (`C_5^4` KF `25v` intact) |
| **$C_7$** | `3` | `3.317667` | `4` | `3.5000` | **PASS `G0`**, sealed `>= 3.5 > vartheta` |
| **$\overline{C_7}$** | `2` | `2.109916` | `3` | `2.3333` | **PASS `G0`**, `W32.3` `3.5 * 7/3 = 8.1667 >= 7` |
| **$G_{27}$** | `6` | `9.000000` | `7` | `<= 7.0` | **PASS positive control:** `M = I - A` has exact `rank_R = rank_{F_7} = 7 < 9` |
| **$P_6 \equiv \overline{H_8} \equiv \overline{K_3}$** | `3` | `3.000000` | `3` | `3.0000` | **PASS:** exact `3.0 = 3.0`, co-homomorphisms verified |
| **$H_8$** | `3` | `3.301694` | `<= 4` | $\bar\chi_f = 3.5$ | **PASS:** $H_8 \le C_7$ co-homomorphism verified |

---

## 3. Part (3b): Permanent Prior-Art Indexing of `constantterm/gln` 16-Pillar Audit

*(Distilled cleanly from `/mnt/nvme2tb/shannon_external/constantterm-gln-INGESTION_REPORT.md` at commit `9924a353b78b2920c20fdf585ae0e302d6206451`, keeping all external `.lean`/`.tex` files on `wick` NVMe only and leaving `ShannonC7/` untouched.)*

### 3.1 Scale, Static Integrity & Verification Caveats
- **Scale:** `129,497` `.lean` files, `18,202,147` lines (`1.24 GB`), `1,169,360` theorems/lemmas, `305,000` definitions, `32,891` structures across `16` top-level pillars, sharded into `53` `lean_lib` targets in `lakefile.toml` (`leanprover/lean4:v4.34.1`, Mathlib `d13f23b`).
- **Public Spec & Static Scan:** `Challenge.lean` (`37,779` lines, `3,858` theorems in `comparator.json`, `permitted_axioms = ["propext", "Quot.sound", "Classical.choice"]`) imports Mathlib's literal `_root_.RiemannHypothesis` alongside textbook Langlands, ABC, Grothendieck–Katz, Zilber–Pink, and Selberg statements. Static scan across all `129,497` files found **`0` custom `axiom`s, `0` `sorry`s outside `Challenge.lean` (`516` spec `sorry`s in `Challenge.lean` by design), `0` `unsafe`, `0` `native_decide`, and `0` `implemented_by`**.
- **Honest Verification Caveat:** `lean`/`lake v4.34.1` is not installed on `wick` and independent Lean kernel compilation of the 18.2M lines was NOT performed (`enable_nanoda: false` in `comparator.json`, plus `elab "new_file"` section resets inside `Challenge.lean`).

### 3.2 Complete 16-Pillar & 20-`GaussianModel`-Subdir Transfer Matrix

| Component | Scale / Substance | $\Theta(C_7)$ Transfer Verdict |
|---|---|---|
| **14 Zero-Transfer Pillars** (`AbcConjecture`, `AbelianVarieties`, `AlgebraicGeometry`, `AnabelianGeometry`, `ArtinConjecture`, `AutomorphicForms`, `Functoriality`, `Motives`, `PCurvature`, `PadicHodgeTheory`, `Reciprocity`, `ZilberPink`, plus `18/20` `GaussianModel` subdirs such as `FormsAsCovers`, `SteinbergForms`, `RankTwo`, `FiniteCovers`, `ArthurParameters`, `QuaternionForms`, `Varieties`, etc.) | Arithmetic/automorphic geometry, $p$-adic Hodge theory, étale $\pi_1$, Galois patching, Witt jets, o-minimal Pfaffian counting, curve correspondences (`Graphs` = $\Gamma_f \subset C \times C$, false-friend name). | **ZERO finite-graph transfer** to `S1`, `S3`, `S4`, or `S6`. |
| **Engine 1 (`GaussianModel/Foundations` + `Results/Clauses/RuledForms`)** | `PlanarCrossing` (`Seed.Claim`, `IsSquare`) $\to$ Hahn–Banach/ultralimit `World L` $\to$ `RuledForm/IndexInequality` (signature-$(1,\infty)$ Lorentzian quadratic form). | **CLOSED:** Single `IsSquare` collapses via Theorem 3.3 (`>= 3.5` on $C_7$); `RuledForm` is PSD-complement (Buckets 38–39 & Cycle 4). |
| **Engine 2 (`GaussianModel/AbcAndZeta/NonTreeFunctional` + `ModuloPrime` + `ForMathlib/AsymptoticSpectrum` + `CatZeroCone` + `FibreResampling`)** | Lean 4 formalization of **OpenAI `#379`** (`PlaneNet.hasNonTreeFunctional`, `IsBox`, `CAT(0)` `EntropyCone` with Shannon chain rule `dist_condProj_sq` and shear `dist_joinAlong_sq_le`). | **PRIOR ART MATCH (`Stage 37 P2_1A`):** `HasNonTreeFunctional` is existential (`IsBox` evaluation collapses to explicit `IsSquare`/matching sums, closed by Theorems 3.1–3.2 except non-diagonal `CR_{0,2}`); `EntropyCone` does not break `C_5` `RADIUS` / $n \gg 1/z$ washout (`S1`/`S6`). |
| **`ForMathlib` Combinatorics/Modular (`BinomialModPrime`, `HeckeExpander`, `SymmDiffClosed`)** | Lucas mod $p$, Cayley diameter $\to$ gap, $\Delta$-closed families. | **NEGATIVE (`S4` `B56`):** Subsumed by `EXTRACTION.md` / Move 105 Track 2 Thm 3.1; $\Delta$-closure fails on subcube sets. |

### 3.3 Three Reusable Lean 4 Engineering Patterns (Archived for Future `ShannonC7/` Work)
1. **`Challenge.lean` + `comparator.json` Spec Decoupling:** Standalone public theorem spec file audited against `Results.All` with an explicit `permitted_axioms` allowlist (`propext`, `Quot.sound`, `Classical.choice`).
2. **53-Shard `lakefile.toml` Decomposition:** Scoped `[[lean_lib]]` targets with `autoImplicit = false`, `relaxedAutoImplicit = false`, and `maxSynthPendingDepth = 3` prevent elaborator/typeclass blowup at large scale.
3. **Zero-Axiom Reusable `ForMathlib` Modules:** Self-contained Lean 4.34.1 primitives (`TensorPowerTrick`, `MethodOfTypes`, `AsymptoticSpectrum`, `CatZeroCone`, `SymmDiffClosed`) available as clean architectural references if `ShannonC7/` formalizes asymptotic-spectrum bounds in the future.

---

## 4. Constructive Adaptation Analysis & Move 107 Prototypes (`conjecture` / Open Design)

Closing the unadapted Stage 37 `P2_1A` $\cap$ `constantterm/gln` mechanisms does **not** end the exploration of asymptotic-spectrum or `CatZeroCone` tools — it isolates **why** those unadapted forms collapsed and defines the exact structural degrees of freedom that must be changed for an adapted mechanism to succeed.

### 4.1 Exact Structural Diagnosis: Which Degrees of Freedom Caused Collapse

| Mechanism | Exact Exploited Degree of Freedom | Why Collapse Occurred |
|---|---|---|
| **Planar `IsSquare` ($ac=bd=1$)** (`Thm 3.3`) | **2-edge cut bottleneck:** Every opposite bipartition $(01\|23)$ or $(03\|12)$ cuts only 2 bonds ($r_2 r_4$ or $r_1 r_3$). | Stage 34 `Thm 34-T2.3(1)` turns any $\boxtimes$-sound 2-cut flattening into a fitting matrix $D(u,w)=T(u_{S_-}, w_{S_+})$ of rank $\ge \operatorname{minrk}_{\mathbb{F}}(G) \ge H_f^{\mathbb{F}}(G)$. |
| **Multi-term `IsSquare` $< 4$ & `K(K1,K2,K3)`** (`Thms 3.1–3.2`) | **Pinned diagonal $T(u,u,u,u)=1$ + `(C3)` scalar fitting:** `T(u,u,v,v)` forces a fitting matrix of $G$, while `K(2,1,0)` / `m01=2+slice` leave at most 2D matrix spans on $\alpha \ge 3$ subgraphs. | Any multi-term sum with $\min_a \sum_t A_t^a B_t^{1-a} < 4$ has $m \le 3$ and collapses to `m=1` 2-cut rank $\le 3$ or `K(K1,K2,0)` ($K_1+K_2 \le 3$), contradicting $\operatorname{minrk}_{\mathbb{F}}(C_7) = 4$. |
| **`constantterm/gln` `RuledForms` & `CatZeroCone`** (§3.2) | **Lorentzian / classical partition closure:** `RuledForm` is signature-$(1,\infty)$ PSD-complement; `CatZeroCone` uses only general probability-space Shannon chain rules and shear subadditivity. | `RuledForm` collapses to $\vartheta(G)$ (Buckets 38–39 & Cycle 4); `CatZeroCone` without $\mathbb{Z}_q^d$ Cayley / `Track M` support constraints cannot separate $C_7$ from `C_5` `RADIUS` trees at $z_5$ or $n \gg 1/z$ washout. |
| **Existential `HasNonTreeFunctional`** (§3.2) | **Non-constructive evaluation:** Existence via diagonalization + Tychonoff compactness forces upper bounds to rely on explicit `IsBox` / `apply_sum_le` decompositions. | Whenever `apply_sum_le` uses wire-product terms (even over non-tree geometries), Crofton cut measure $\nu_{\mathrm{sep}} \ge W(S)$ forces single-wire cut weights $\sum_{e \in \partial S_-} w_e \ge 1$. |

### 4.2 Four Concrete Adaptation & Hybridization Prototypes for Move 107

Every prototype below is explicitly tagged `conjecture` (unproved asymptotic design) and specifies the exact obstruction bypassed, Calibration Compass failure modes, and a concrete Move 107 test:

1. **Prototype A (`conjecture`, `S3`): Non-Diagonal Class #1 $\widetilde{\mathrm{CR}}_{0,2}$ (`Ref(Q)` at $m_{01} \ge 2$) & Balanced $k=4$ Entangled Krein Nuclear Norms:**
   - *Obstruction avoided:* Bypasses **both** `Thm 3.1` (bounded matching-term counts) and `Stage 38 Thm D2-2b` ($k=3$ odd-order Krein $e^{+t}$ boost penalty).
   - *Mechanism:*
     - *(A1 — `Ref(Q)` over $\mathbb{C}$ / $\mathbb{Q}(\cos\pi/7)$):* Allow **arbitrary-rank** matrices in `K(2, K2, K3)` (or general non-diagonal Class #1 tensors with $\mathrm{CR}_{0,2}(T) \le 3$) where `Ref(span{Q_1, Q_2}) \supsetneq span{Q_1, Q_2}` (possible over $\mathbb{C}$ at $m_{01} \ge 2$: e.g., $B_1 = E_{11}, B_2 = E_{12}+E_{21}$), checking whether non-diagonal interference can achieve $\mathrm{CR}_{0,2}(T) \le 3$ on $C_7$ or $\widetilde{\mathrm{CR}}_{0,2}(T^{\otimes 2}) < 3.5^2$.
     - *(A2 — Balanced $k=4$ Krein Nuclear Norm):* Unlike $k=3$ (`e^t e^t e^{-t} = e^{+t}`), $k=4$ balanced $(+,+, -, -)$ Krein projections cancel hyperbolic boosts identically ($e^{2t} e^{-2t} = 1$), allowing genuinely entangled 4-party blocks (where $\| \cdot \|_{\pi, \mathbb{C}} > \|\mathrm{flat}\|_1$ survives regularization by `Stage 38 Thm D2-2`) without an $e^{+t}$ soundness penalty on $\overline{K_2}$.
   - *Calibration Compass risks:* Over-killing $\Theta(C_5)=\sqrt{5}$ (if Krein superadditivity fails on oblique $\overline{K_2}$ at $k=4$) or failing `W32.3` ($\Phi(\overline{C_7}) \le 2.109916$).
   - *Move 107 constructive test:* Run exact complex `4-party` projective nuclear norm stress-tests on $\overline{K_2}$ across boost $t \in [0, 1.5]$ and oblique angles (checking $\ge 2\|W_4\|_{\pi,\mathbb{C}}$), and run `Ref(Q)` non-diagonal rank-3 tensor parameterization searches on $C_7$ over $\mathbb{Q}(\cos(\pi/7))$ / $\mathbb{C}$.

2. **Prototype B (`conjecture`, `S1 <-> S6`): Hybridizing `constantterm/gln` `CatZeroCone` + `FibreResampling` with `Track M` Primal $p \ge 0$ Support Constraints:**
   - *Obstruction avoided:* Bypasses `CatZeroCone`'s lack of graph structure AND `Track M` `3pt S3-DNN`'s $(\pm 1, \ge 2)$ pseudo-moment routing drift (`Move 105 Track 1`).
   - *Mechanism:* Map a genuine code distribution $p \in \Delta(\mathbb{Z}_q^d)$ together with its coordinate-projection partitions $\kappa_S(x) = x|_S$ into `CatZeroCone` (`‖infoComp κ‖^2 = H(κ)`), coupling `constantterm/gln`'s `dist_condProj_sq` (chain rule) and `dist_joinAlong_sq_le` (shear subadditivity) **plus 4-coordinate Zhang–Yeung non-Shannon inequalities** directly to `Track M`'s $(L_{u_1}^{\otimes (d-k)} \otimes Q_7^{\otimes k})$ collision-shell moments $R_p$. Because $(\pm 1, \ge 2)$ pseudo-moments violate joint 4-coordinate entropy / shear realizability, this targets the exact non-realizability mechanism of `3pt S3-DNN` drift.
   - *Calibration Compass risks:* Must pass `C_5^4` KF (`25v`, `-16/625` — satisfied by any valid $p$-inequality, since KF is an actual distribution!) and MUST be checked against `C_5` `RADIUS` translated trees at $z_5$ ($E_{z_5} \to 0$) to avoid the Move 104–105 `E_z` trap.
   - *Move 107 constructive test:* Formulate the tensorizing `CatZeroCone` + Zhang–Yeung + `Track M` primal LP/conic program on $C_5^3, C_5^4$ KF, $C_5$ `RADIUS` trees, and $Q_7^{2,3}$ (`d=2 -> 3` non-drift check).

3. **Prototype C (`conjecture`, `S3`): `G0`-Normalized Non-Commutative Tracial `ANTI` Commutator Functional (`ForMathlib/AsymptoticSpectrum` $\times$ `NPA_2^{tr}`):**
   - *Obstruction avoided:* Bypasses `Stage 34 Thm 34-T2.B3(4)` (where single-shot `NPA_2^{tr}` fails `G0` on $C_5$: `2.0 < \sqrt{5}`) and `Stage 38 Thm D2-3(3)` (Connes-embeddable uniform-completion collapse of $O_1^{\mathrm{vN}}$).
   - *Mechanism:* Keep `Stage 34`'s exact `[P_u, P_v]` antisymmetric commutator block (which drove $G_{27}$ from `9.0 -> 6.0` in `NPA_2^{tr}`), but embed it into a $\boxtimes$-submultiplicative tracial moment/asymptotic-spectrum functional calibrated so `C_5 = \sqrt{5}` and `C_5 \boxtimes \overline{C_5} = 5` (e.g., via $p \in (0, 1]$ weighted non-commutative `II_1` projections with explicit `G0` normalization rather than unnormalized $\sum \tau(P_v)$), or test non-Connes-embeddable (`MIP* = RE`) microstate sequences where `Thm D2-3(3)` does not apply.
   - *Calibration Compass risks:* Failing `C_5 = \sqrt{5}`, `P_6 = 3`, or $\boxtimes$-submultiplicativity on $C_5^2$ / $G_{27}^3$ (`M95`: `505.2 > 7^3` under fixed-level `NPA-2`).
   - *Move 107 constructive test:* Check `C_5, C_5^2, G_{27}, H_8, P_6` against candidate `G0`-normalized tracial commutator relaxations before evaluating $C_7$.

4. **Prototype D (Engineering, `ShannonC7/`): `Challenge.lean` + `ForMathlib` Lean 4 Integration Pattern:**
   - *Mechanism:* When Move 107+ produces a new asymptotic theorem or `S1`/`S4` closure ready for Lean 4 certification, adopt `constantterm/gln`'s `Challenge.lean` + `comparator.json` `permitted_axioms` gate, 53-shard `lakefile.toml` scoping (`autoImplicit = false`), and `ForMathlib/Analysis/TensorPowerTrick.lean` + `Entropy/MethodOfTypes.lean` patterns inside `ShannonC7/` (only when explicitly authorized).

---

## 5. Verification Summary

Running locally on macOS (`OMP_NUM_THREADS=1 ... CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error research/08_open_exploration/2026-12-31_move106-3pt-b56-stage37-gln/checks/check_track3_stage37_gln.py`):
- **`status`: `PASS`** (`exit 0`, zero warnings).
- Verified: `27/64` Class #1 masks (`peel_orders = 0`), all `8/8` $\mathbb{F}_7$ positive witnesses, `21/21` $C_7$ pair removals (`alpha = 3`), `27/27` $D_7$ orbits of `K(2,1,0)` Subcase `(3iii)`, `613` `IsSquare` $< 4$ cases, exact $\mathbb{Q}(2\cos(\pi/7))$ `Fraction` identities + `CLARABEL` SDPs (`diff <= 3.5e-9`), and the full Calibration Quartet (`C_5, C_5^4` KF, `C_7, \overline{C_7}, G_{27}, P_6, H_8, W32.3`).

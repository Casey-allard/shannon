# Move 152 Phase 1 — Track 3 (`Ω-4` Redirected): `B49` Coupled Anchor Histories & Level-2 Synchronous Tracial NPA — Mandatory $G_{27}$ Gate Verdict

**Chair:** `statphys-quantum-info` (Chair 4)  
**Campaign:** `research/08_open_exploration/2027-01-02_move152-blueprint-execution-h1-h2-omega4-h3g27-multiframe/`  
**Base HEAD:** `fc62357ab` (post-Move 151) · **Certified $\Theta(C_7)$ Corridor:** **UNCHANGED**  
`3.258840066218353 [Lean 4] < 3.2588407547461085 [d=700 C23] < 3.258858884021 [Ocean] < Theta(C_7) <= vartheta(C_7) = 3.3176672073940954 [Lean 4]`

---

## Executive Summary & Mandatory Gate-0 Verdict

Following Opus 5.5's preflight vetting (`#54`) and coordinator kickoff (`#57`), Track 3 executed **zero** work on the killed routes (`Step 16 Thm 16-B3` and `exp206/211` fixed 6-block coefficients) and attacked **Gate 0** directly: testing whether coupling distinct anchor histories in synchronous tracial NPA (`SyncNPA_2^{comm}`, `SyncNPA_2^{tr}`, `Las_2^{card}`) breaks both the `TRACIAL.md`/`LOCALIZERS.md` flat pair-kernel collapse AND Stage 34 `Thm 34-T1.4`'s Haemers-blindness (`> 7`) on $G_{27} = \overline{\mathrm{Schl\ddot{a}fli}}$ ($\alpha(G_{27})=6$, $\Theta(G_{27}) \le \mathcal{H}_{\mathbb{R}}(G_{27}) = 7 < \vartheta(G_{27}) = 9$).

> **DECISIVE GATE-0 VERDICT — SPLIT OUTCOME, LEVEL-2 COUPLED-ANCHOR `B49`/`S2` ESCAPE CLOSED:**
> 1. **Gate 0 Part (b) — PASS (`TRACIAL.md` / `LOCALIZERS.md` flat pair-kernel BREAKS, `proved` + `numerical`):** Coupling distinct anchor histories breaks the verbatim `LOCALIZERS.md` $r=4$ flat pair-kernel immediately at $d=2$ on $C_7^{\boxtimes 2}$ (same-anchor `B1 = +0.00519` at $k=8$, `+0.00146` at $k=9$ while coupled-anchor `M_2(\xi=(0,3)) = -0.00052, -0.00930` and `M_2(\xi=(3,3)) = -0.00173, -0.01804`), and collapses it exponentially across all $d$ via Stage 35 `Thm 35-T1.2` ($k^{1/d} \le 2.741618 \ll \vartheta(C_7) = 3.317667$).
> 2. **Gate 0 Part (a) — FAIL / CLOSED (FULL Level-2 Coupled-Anchor Synchronous Tracial NPA IS STILL HAEMERS-BLIND ON $G_{27}^{\boxtimes n}$, `proved` algebra + `numerical` [certified strict-PD on non-null space]):**
>    Despite beating `Move 95` 6-block (`56.966 -> 42.428`), unconstrained `Las_2` (`42.621 -> 42.428`), and unconstrained non-commutative `NPA_2^{tr}` (`45.388 -> 42.428`) at $n=2$, escalating to **$G_{27}^{\boxtimes 3}$** (`19,683` vertices, `5,195` degree-4 orbits, `92` exact cardinality equations, **`797` Wedderburn blocks** across all four $S_k$-isotypic irreps) **shatters Haemers' $7^3 = 343$ at exact integer cardinality $k = 351 > 343$** (`min_y = +9.77e-13 > 0`, `card_err = 5.55e-17`, **`0 / 797` negative blocks**, worst relative eigenvalue `-2.30e-16`, strictly positive non-null spectral floor `+8.03e-7` at $k=351$ and `+1.195e-5` at $k=344$).
>    By our proved $S_k$-isotypic decomposition (**Thm T3.1**), commutative-to-non-commutative dominance, and exact integer-$k$ Kronecker supermultiplicativity (**Thm T3.2**):
>    $$\liminf_{n \to \infty} \mathrm{SyncNPA}_2^{\mathrm{tr}}(G_{27}^{\boxtimes n})^{1/n} \;\ge\; \liminf_{n \to \infty} \mathrm{SyncNPA}_2^{\mathrm{comm}}(G_{27}^{\boxtimes n})^{1/n} \;\ge\; 351^{1/3} = \mathbf{7.05400406\dots} \;>\; 7 \;\ge\; \Theta(G_{27}).$$
> 3. **Strict Gate-0 Discipline Honored:** Because Gate 0 Part (a) **fails**, Track 3 **closes** the entire Level-2 coupled-anchor synchronous tracial `B49`/`S2` route as Haemers-blind and **keeps $C_7$ strictly locked** (zero speculative $C_7$ upper claims).

### Gate-0 Scorecard Table

| Question / Requirement (`#54` & `#57`) | Verdict | Quantitative Evidence | Epistemic Tag |
|---|---|---|---|
| **Killed routes avoided** (`Step 16 Thm 16-B3`, `exp206/211` 6-block) | **COMPLIANT** | Zero compute or analysis spent on either killed route | `proved` (audit) |
| **Gate 0(b):** Does `TRACIAL.md` / `LOCALIZERS.md` flat pair-kernel break under coupled anchors? | **YES — BREAKS** | $C_7^{\boxtimes 2}$ verbatim $r=4$ Gibbs: `B1 > 0` (`+0.00519`, `+0.00146`) while `M_2 < 0` (`-0.00173`, `-0.01804`) at $k=8,9$; all-$d$ collapse $\le 2.7416$ (`Thm 35-T1.2`) | `proved` + `numerical` |
| **Gate 0(a):** Does coupled-anchor `SyncNPA_2^{comm}` / `SyncNPA_2^{tr}` break `Move 95` & `Thm 34-T1.4` (`> 7`) on $G_{27}^{\boxtimes n}$? | **NO — STILL HAEMERS-BLIND (`>= 7.0540 > 7`)** | Beats `Move 95` (`7->6`, `56.97->42.43`) at $n=1,2$, but at $n=3$ certifies exact integer $k = 351 > 343 = 7^3$ across all 797 blocks of `M2, Std, B22, B211` | `proved` (alg) + `numerical` (strict-PD cert) |
| **New non-commutative benchmark:** Exact `NPA_2^{tr}(G_{27}^{1,2})` | **MEASURED** | $n=1$: exact `6.000000`; $n=2$: unrestricted `45.3882` (`+6.49%` above `Las_2 = 42.6211`), `nonneg_all = 43.3708` (`+1.76%`) | `numerical` (dual-solver) |
| **Structural reason for Level-2 failure** | **EXPLAINED** | Exact large-$k$ diagonal dominance (`Prop T3.4`): non-trivial $S_k$-blocks `(k-1,1),(k-2,2),(k-2,1,1)` scale with $+O(k), +O(k^2)$ diagonals and add zero tightening beyond `Las_2^{card}` | `proved` |
| **$C_7$ upper claims** | **LOCKED** | Not run / not claimed per strict Gate-0 stop rule | `proved` (protocol) |

---

## §1. Exact Algebraic Theory of Coupled-Anchor Synchronous Tracial NPA (`proved`)

### 1.1 Definition of Coupled-Anchor Synchronous Tracial Relaxations
For a graph $G = (V, E)$ and integer target cardinality $k \ge 1$, the **synchronous $k$-independent-set $*$-algebra** $\mathcal{A}_k^{\mathrm{sync}}(G)$ is generated by projections $\{E_{i,u} : i \in [k],\, u \in V\}$ subject to:
1. $E_{i,u}^* = E_{i,u} = E_{i,u}^2$ and $\sum_{u \in V} E_{i,u} = 1$ for every slot $i \in [k]$ (hence $E_{i,u} E_{i,v} = \delta_{u,v} E_{i,u}$);
2. $E_{i,u} E_{j,v} = 0$ whenever $i \neq j$ and $u \simeq v$ (i.e., $u = v$ or $\{u,v\} \in E$).

In a tracial state $\tau : \mathcal{A}_k^{\mathrm{sync}}(G) \to \mathbb{C}$ (invariant under slot permutations $S_k$ and graph automorphisms $\mathrm{Aut}(G)$), the **level-$r$ coupled-anchor synchronous tracial NPA relaxation** $\mathrm{SyncNPA}_r^{\mathrm{tr}}(G, k)$ requires the full moment matrix $\Gamma_r(\tau) \succeq 0$ indexed by all words of length $\le r$ in $\{E_{i,u}\}$, **explicitly coupling distinct anchor slots $i \neq j$ and distinct vertex histories in one quadratic form** — precisely the missing test identified in [`LOCALIZERS.md`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/LOCALIZERS.md#L13) and `B49`. Its commutative restriction ($[E_{i,u}, E_{j,v}] = 0$) is denoted $\mathrm{SyncNPA}_r^{\mathrm{comm}}(G, k)$, with vertex-indicator operators $X_u := \sum_{i=1}^k E_{i,u}$ satisfying $X_u^2 = X_u$, $X_u X_v = 0$ on edges, and exact cardinality $\sum_{u \in V} X_u = k$.

Define the real/integer thresholds:
$$\mathrm{SyncNPA}_r^{\mathrm{comm}}(G) := \sup\{k \ge 1 : \mathrm{SyncNPA}_r^{\mathrm{comm}}(G, k) \text{ feasible}\}, \qquad \mathrm{SyncNPA}_r^{\mathrm{tr}}(G) := \sup\{k \ge 1 : \mathrm{SyncNPA}_r^{\mathrm{tr}}(G, k) \text{ feasible}\}.$$

### 1.2 Theorem T3.1 (`proved` + exact verification): Exact $S_k$-Isotypic Decomposition of Full Coupled-Anchor $\mathrm{SyncNPA}_2^{\mathrm{comm}}(G, k)$

**Statement.** *Let $k \ge 4$, and let $\tau$ be an $S_k$-invariant commutative tracial linear functional on words of degree $\le 4$ in $\mathcal{A}_k^{\mathrm{sync}}(G)$ with subset moments $y_S := \tau\bigl(\prod_{u \in S} X_u\bigr) = (k)_{|S|} \tau(E_{1,u_1} \cdots E_{|S|,u_{|S|}})$ for independent sets $|S| \le 4$ (so $y_\emptyset = 1$ and $y_S = 0$ on non-independent sets). Then $\tau$ satisfies the exact synchronous cardinality relations $\sum_{v \in V} y_{S \cup \{v\}} = k y_S$ ($|S| \le 3$) and the FULL coupled-anchor level-2 Gram matrix $\Gamma_2(\tau) \succeq 0$ on the entire basis $\{1\} \cup \{E_{i,u}\} \cup \{E_{i,u} E_{j,v} : i \neq j,\, (u,v) \in \mathcal{O}_2\}$ (where $\mathcal{O}_2 = \mathcal{I}_2^+ \oplus \mathcal{I}_2^-$ is the space of ordered non-edge pairs) **if and only if** $y \ge 0$, $\sum_{v \in V} y_{S \cup \{v\}} = k y_S$ ($|S| \le 3$), and **EXACTLY FOUR** reduced PSD blocks hold:*
1. **Trivial irrep $(k)$ (multiplicity $1$):** On $\{1\} \cup V \cup \mathcal{I}_2^+$ (symmetric unordered non-edge pairs), the standard Lasserre-2 moment matrix
   $$M_2(y) \succeq 0.$$
2. **Standard irrep $(k-1, 1)$ (multiplicity $k - 1$):** On all ordered non-edge pairs $\mathcal{O}_2$ (note the degree-1 $(k-1,1)$ span lies in the image of $\mathcal{O}_2$ via $\sum_v E_{i,u} E_{j,v} = E_{i,u}(1 - E_{j,u})$ and the cardinality identity),
   $$\bigl(M_{(k-1,1)}\bigr)_{(u,v),(x,w)} = \begin{cases} (k - 1) y_{\{u, v, w\}} & u = x, \\ -y_{\{u, x, v, w\}} & u \neq x \end{cases} \;\;=\;\; \Bigl(k \bigoplus_{u \in V} L^{(u)} - M_2^{\mathrm{ord}}\Bigr) \succeq 0,$$
   where $L^{(u)}_{v,w} = y_{\{u,v,w\}}$ is the vertex-$u$-anchored localizer and $(M_2^{\mathrm{ord}})_{(u,v),(x,w)} = y_{\{u,v,x,w\}}$.
3. **Symmetric traceless irrep $(k-2, 2)$ (multiplicity $\frac{k(k-3)}{2}$, active for $k \ge 4$):** On unordered non-edge pairs $\mathcal{I}_2^+$,
   $$\bigl(M_{(k-2,2)}\bigr)_{\{u,v\},\{x,w\}} = \begin{cases} (k-2)(k-3) y_{\{u,v\}} & |\{u,v\}\cap\{x,w\}| = 2, \\ -(k-3) y_{\{u,v,x,w\}} & |\{u,v\}\cap\{x,w\}| = 1, \\ +2\, y_{\{u,v,x,w\}} & |\{u,v\}\cap\{x,w\}| = 0 \end{cases} \;\;\succeq\;\; 0.$$
4. **Exterior irrep $(k-2, 1, 1)$ (multiplicity $\frac{(k-1)(k-2)}{2}$, active for $k \ge 3$):** On antisymmetric non-edge pairs $\mathcal{I}_2^-$ (basis $|u,v\rangle - |v,u\rangle$ for $u < v$),
   $$\bigl(M_{(k-2,1,1)}\bigr)_{(u,v),(x,w)} = \begin{cases} (k-2) y_{\{u,v\}} & (u,v) = (x,w), \\ -y_{\{u,v,x,w\}} & u=x \text{ or } v=w \text{ (not both)}, \\ +y_{\{u,v,x,w\}} & u=w \text{ or } v=x, \\ 0 & |\{u,v\}\cap\{x,w\}| = 0 \end{cases} \;\;\succeq\;\; 0.$$

**Proof Sketch & Independent Concrete Verification (`K_6^c, k=5`):** Under the slot action of $S_k$, the permutation module on ordered distinct pairs $(i, j)$ ($i \neq j$) decomposes as $\mathbb{C}^{k(k-1)} \cong (k) \oplus 2(k-1,1) \oplus (k-2,2) \oplus (k-2,1,1)$, where the two copies of $(k-1,1)$ correspond to symmetric/antisymmetric combinations of the first and second slot; coupling with $V$-indices merges the two copies of $(k-1,1)$ into the single ordered-pair block $\mathcal{O}_2 = \mathcal{I}_2^+ \oplus \mathcal{I}_2^-$, while the cardinality identity $\sum_{j \neq i} E_{i,u} E_{j,v} = (k-1) E_{i,u}$ eliminates the degree-1 $(k-1,1)$ rows as linear combinations of $\mathcal{O}_2$. Projecting $\tau(E_{i,u} E_{j,v} E_{a,x} E_{b,w}) = y_{\{u,v,x,w\}} / (k)_{|\{u,v,x,w\}|}$ (zero if any slot index conflicts with two distinct vertices or two distinct slots share one vertex) onto canonical highest-weight vectors of each irrep yields the exact falling-factorial coefficients above.  
*Concrete machine check* ([`t3_npa2tr_and_gibbs_audit.py`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2027-01-02_move152-blueprint-execution-h1-h2-omega4-h3g27-multiframe/scripts/t3_npa2tr_and_gibbs_audit.py), [`t3_npa2tr_and_gibbs_audit.json`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2027-01-02_move152-blueprint-execution-h1-h2-omega4-h3g27-multiframe/data/t3_npa2tr_and_gibbs_audit.json)): On $K_6^c$ at $k=5$ with a generic non-uniform vertex-dependent 5-set distribution (`full_dim = 631`), exact projection onto the four irreps matches the full $631 \times 631$ Gram matrix to max absolute error `Std: 8.33e-17`, `B22: 1.11e-16`, `B211: 5.55e-17`, and reconstructs exact rank `1*6 + 4*24 + 5*9 + 6*10 = 207 === 207`. $\square$

### 1.3 Theorem T3.2 (`proved`): Exact Integer-$k$ Kronecker Supermultiplicativity & Hierarchy Dominance

**Statement.** *For all graphs $G, H$, every level $r \ge 1$, and all integers $k_1, k_2 \ge 1$:*
1. *(Hierarchy Dominance):* Every commutative state on $\mathcal{A}_k^{\mathrm{sync}}(G)$ is a valid tracial state on $\mathcal{A}_k^{\mathrm{sync}}(G)$, and setting $P_u := \sum_{i=1}^k E_{i,u}$ embeds any $\mathcal{A}_k^{\mathrm{sync}}(G)$ tracial state into the unslotted tracial projector algebra $\mathrm{NPA}_r^{\mathrm{tr}}(G)$ with $\sum_u \tau(P_u) = k$:
   $$\alpha(G) \;\le\; \mathrm{SyncNPA}_r^{\mathrm{comm}}(G) \;\le\; \mathrm{SyncNPA}_r^{\mathrm{tr}}(G) \;\le\; \mathrm{NPA}_r^{\mathrm{tr}}(G).$$
2. *(Exact Integer-$k$ Kronecker Supermultiplicativity):* If $\tau_1$ is feasible for $\mathrm{SyncNPA}_r^{\mathrm{comm}}(G, k_1)$ (respectively $\mathrm{SyncNPA}_r^{\mathrm{tr}}(G, k_1)$) and $\tau_2$ is feasible for $\mathrm{SyncNPA}_r^{\mathrm{comm}}(H, k_2)$ (respectively $\mathrm{SyncNPA}_r^{\mathrm{tr}}(H, k_2)$), then defining the product-slot projections on $G \boxtimes H$ with $k_1 k_2$ slots indexed by $(i_1, i_2) \in [k_1] \times [k_2]$,
   $$\widetilde{E}_{(i_1, i_2), (u_1, u_2)} := E^{(1)}_{i_1, u_1} \otimes E^{(2)}_{i_2, u_2},$$
   with product tracial functional $\widetilde{\tau} := \tau_1 \otimes \tau_2$, yields a feasible point of $\mathrm{SyncNPA}_r^{\mathrm{comm}}(G \boxtimes H, k_1 k_2)$ (respectively $\mathrm{SyncNPA}_r^{\mathrm{tr}}(G \boxtimes H, k_1 k_2)$). Consequently:
   $$\bigl\lfloor \mathrm{SyncNPA}_r^{\mathrm{comm}}(G \boxtimes H) \bigr\rfloor \;\ge\; \bigl\lfloor \mathrm{SyncNPA}_r^{\mathrm{comm}}(G) \bigr\rfloor \cdot \bigl\lfloor \mathrm{SyncNPA}_r^{\mathrm{comm}}(H) \bigr\rfloor,$$
   and identically for $\mathrm{SyncNPA}_r^{\mathrm{tr}}$. In particular, a single **integer** witness $k_0 \in \mathbb{Z}_{\ge 1}$ feasible for $\mathrm{SyncNPA}_r^{\mathrm{comm}}(G^{\boxtimes m}, k_0)$ unconditionally proves
   $$\liminf_{n \to \infty} \mathrm{SyncNPA}_r^{\mathrm{tr}}(G^{\boxtimes n})^{1/n} \;\ge\; \liminf_{n \to \infty} \mathrm{SyncNPA}_r^{\mathrm{comm}}(G^{\boxtimes n})^{1/n} \;\ge\; k_0^{1/m}.$$

**Proof.** $\widetilde{E}_{(i_1,i_2),(u_1,u_2)}$ are self-adjoint projections summing over $(u_1,u_2)$ to $1 \otimes 1 = 1$. If $(i_1,i_2) \neq (j_1,j_2)$ and $(u_1,u_2) \simeq_{G \boxtimes H} (v_1,v_2)$, then $u_1 \simeq_G v_1$ and $u_2 \simeq_H v_2$; since at least one slot coordinate differs (say $i_1 \neq j_1$), $E^{(1)}_{i_1,u_1} E^{(1)}_{j_1,v_1} = 0$, hence $\widetilde{E}_{(i_1,i_2),(u_1,u_2)} \widetilde{E}_{(j_1,j_2),(v_1,v_2)} = 0$. Every word $w$ of length $\le r$ in $\widetilde{E}$ factors as $w_1 \otimes w_2$ with $\deg(w_1), \deg(w_2) \le r$, so the level-$r$ moment matrix $\Gamma_r(\widetilde{\tau})$ is a principal submatrix of $\Gamma_r(\tau_1) \otimes \Gamma_r(\tau_2) \succeq 0$. Averaging over $S_{k_1 k_2}$ preserves PSD and all synchronous relations. $\square$

### 1.4 Theorem T3.3 (`proved`): Exact Hypergeometric $k$-Thinning Monotonicity & Strict-Interior Lift

**Statement.** *Let $4 \le k_1 < k_2$ (real or integer). If $y = \{y_S\}_{|S| \le 4}$ satisfies $\mathrm{SyncNPA}_2^{\mathrm{comm}}(G, k_2)$ (all four $S_{k_2}$-blocks $\succeq 0$ and $\sum_v y_{S \cup \{v\}} = k_2 y_S$ for $|S| \le 3$), then the hypergeometric subsampled moment vector*
$$\widetilde{y}_S := \frac{(k_1)_{|S|}}{(k_2)_{|S|}}\, y_S \qquad (|S| \le 4)$$
*satisfies:*
1. *(Exact Cardinality Preservation):* $\sum_{v \notin S} \widetilde{y}_{S \cup \{v\}} = (k_1 - |S|) \widetilde{y}_S$ holds **identically** for all $|S| \le 3$.
2. *(Exact Positivity & Strict-Interior Lift):* For integer $k_1 < k_2$, $\widetilde{y}$ is the exact marginal of restricting $\tau$ to a uniformly random $k_1$-slot subset $T \subset [k_2]$ ($\widetilde{E}_{a, u} = E_{\pi(a), u}$), so every quadratic form in degree-$\le 2$ monomials of $\widetilde{E}$ is an average of degree-$\le 2$ squares in $\mathcal{A}_{k_2}^{\mathrm{sync}}(G)$ and remains $\succeq 0$ across all four $S_{k_1}$-blocks. Moreover, writing $p_m := (k_1)_m / (k_2)_m$ ($1 > p_1 > p_2 > p_3 > p_4 > 0$), on the pair subblock of $M_2(\widetilde{y})$:
   $$\widetilde{M}_2^{\mathrm{pair}} = p_4 M_2^{\mathrm{pair}}(y) + (p_3 - p_4)\bigl(\text{overlap-}\ge 1 \text{ PSD}\bigr) + (p_2 - p_3)\operatorname{diag}(y_2),$$
   which adds a strictly positive $\Omega\bigl((k_2 - k_1)/k_2\bigr)$ lift to every eigenvalue orthogonal to the exact cardinality nullspace $K_{\mathrm{card}}(k_1)$ — allowing an approximate solver witness at $k_2$ (with $O(10^{-6})$ residual) to yield a **machine-precision, zero-negative-block strict-PD certificate** at integer $k_1 < k_2$. $\square$

### 1.5 Proposition T3.4 (`proved`): Exact Large-$k$ Dominance Explaining Why Non-Trivial $S_k$-Blocks Are Slack

Rewriting the three non-trivial $S_k$-blocks of **Theorem T3.1** as operator combinations of $M_2$, the vertex localizers $L^{(u)}$, and $\operatorname{diag}(y_2)$:
$$M_{(k-1,1)} = k \bigoplus_u L^{(u)} - M_2^{\mathrm{ord}}, \qquad M_{(k-2,2)} = 2 M_2^{\mathrm{unord}} - (k-1)\sum_u P_u L^{(u)} P_u^\top + (k-1)(k-2)\operatorname{diag}(y_2),$$
$$M_{(k-2,1,1)} = k \operatorname{diag}(y_2) - \sum_u \widetilde{L}^{(u)}.$$
In every non-trivial block, the leading positive term scales one full power of $k$ faster than the negative coupling term ($+O(k) \bigoplus_u L^{(u)}$ vs $-M_2^{\mathrm{ord}}$; $+O(k^2)\operatorname{diag}(y_2)$ vs $-O(k) \sum P_u L^{(u)} P_u^\top$; $+O(k)\operatorname{diag}(y_2)$ vs $-\sum \widetilde{L}^{(u)}$). Consequently, whenever $k \gg 1$ (and empirically already at $G_{27}^{\boxtimes 2}$ with $k \approx 42.4$ and $G_{27}^{\boxtimes 3}$ with $k \approx 351$), all three non-trivial $S_k$-blocks lie deep inside the strictly positive interior (relative non-null floors `5.3e-2`, `6.3e-2`, `8.6e-4` vs `M_2`'s `2.1e-6`), leaving `Las_2^{card}` (`M_2(y) \succeq 0` + exact cardinality equations) as the **sole** binding constraint of full coupled-anchor $\mathrm{SyncNPA}_2^{\mathrm{comm}}$. $\square$

---

## §2. Gate 0 Part (b) — Exact Breakdown of `TRACIAL.md` / `LOCALIZERS.md` Flat Pair-Kernel in Coupled-Anchor Blocks (`proved` + `numerical`)

We implemented the **exact verbatim** $r = 4$ flat pair-kernel density from [`TRACIAL.md`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/TRACIAL.md#L25-L31) and [`LOCALIZERS.md`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/LOCALIZERS.md#L16-L18) on $C_7^{\boxtimes 2}$ ($N = 49$, $\vartheta(C_7)^2 = 11.006916$):
$$g(0)=1, \quad g(j) = -\frac{\cos(6\pi j/7)}{\cos(\pi/7)}\;(j\neq 0), \quad G(x) = \prod_{i=1}^2 g(x_i), \quad W(x,y) = 1 - G(x-y),$$
$$\mu_4(x_1, x_2, x_3, x_4) = \frac{1}{Z_4} \prod_{1 \le i < j \le 4} W(x_i, x_j), \qquad y_A = (k)_{|A|} \, \mathbb{P}_{\mu_4}(\text{ordered prefix} = A).$$
Exact marginalization gives $Z_4 / N^4 = 0.53277251$ and satisfies all exact cardinality identities $\sum_x y_{A\cup\{x\}} = k y_A$ ($|A| \le 3$) to `< 1e-14`. Evaluating both the same-anchor `TRACIAL.md` blocks (`B0 = I + (k-1)P'`, `B1 = D' + (k-2)L`) and the coupled-anchor Fourier blocks $M_2(\xi)$ and $M_{(k-1,1)}(\xi)$ ([`t3_npa2tr_and_gibbs_audit.py`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2027-01-02_move152-blueprint-execution-h1-h2-omega4-h3g27-multiframe/scripts/t3_npa2tr_and_gibbs_audit.py), [`t3_npa2tr_and_gibbs_audit.json`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2027-01-02_move152-blueprint-execution-h1-h2-omega4-h3g27-multiframe/data/t3_npa2tr_and_gibbs_audit.json)):

| Cardinality $k$ on $C_7^{\boxtimes 2}$ | `B0` Lovász (`I+(k-1)P'`) | **`B1` Same-Anchor (`D'+(k-2)L`)** | **Coupled `M_2(\xi=(0,3))`** | **Coupled `M_2(\xi=(3,3))`** | **Coupled `M_2(\xi=(0,1))`** | **Coupled `Std(\xi=(3,3))`** |
|---:|---:|---:|---:|---:|---:|---:|
| **`k = 7.0`** | `+0.38061` | **`+0.00677` (PASS)** | `+0.00000` (PASS) | `-0.00000` (PASS) | `+0.00000` (PASS) | `-0.00000` (PASS) |
| **`k = 8.0`** | `+0.27738` | **`+0.00519` (PASS)** | **`-0.00052` (FAIL)** | **`-0.00173` (FAIL)** | `+0.00000` | `-0.00000` |
| **`k = 9.0`** | `+0.17414` | **`+0.00146` (PASS)** | **`-0.00930` (FAIL)** | **`-0.01804` (FAIL)** | **`-0.01066` (FAIL)** | `+0.00000` |
| **`k = 10.0`** | `+0.07091` | `-0.00492` (FAIL) | `-0.02569` (FAIL) | `-0.05353` (FAIL) | `-0.05451` (FAIL) | **`-0.07788` (FAIL)** |

- **All-$d$ Analytic Collapse (`proved` via Stage 35 `Thm 35-T1.2`):** In [`BEAT1_T35_1_SOS_SEAL_C7.md`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/05_exact_theta_stages/stage35_chiral_flux_sos_exact/beat1/BEAT1_T35_1_SOS_SEAL_C7.md#L88-L108), the $2 \times 2$ principal submatrix of coupled-anchor $M_2(\xi = (0,\dots,0,3))$ on `{singleton 0, Hamming-weight-1 pair d_*=(0,...,0,1)}` proves that for ANY $d$, the `TRACIAL.md` / `LOCALIZERS.md` flat pair-kernel $W(x) = 1 - G(x)$ violates $M_2 \succeq 0$ unless
  $$k(d) \;\le\; O\!\left(\bigl(r_1^3 (\textstyle\sum \eta^2)^2\bigr)^{-d/3} \vartheta(C_7)^d\right) \;=\; O\bigl(2.741618^d\bigr) \;\ll\; 3.317667^d = \vartheta(C_7)^d.$$
- **Diagnostic Lesson (Validating `LOCALIZERS.md` Scope Warning):** Gate 0 Part (b) passes cleanly — flat pair-kernels CANNOT survive coupled-anchor $M_2(y)$. However, as [`LOCALIZERS.md`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/LOCALIZERS.md#L61) explicitly warned (*"Failure of one witness would still leave the optimum to bound"*), non-flat **fiber-spiked** pseudo-moments can evade this witness failure — which is precisely what happens on $G_{27}^{\boxtimes 3}$ in §3 below!

---

## §3. Gate 0 Part (a) — Complete $G_{27}^{1, 2, 3}$ Coupled-Anchor & Non-Commutative Tracial Benchmark (`numerical` — certified strict-PD on non-null space)

### 3.1 Master $G_{27}^{\boxtimes n}$ Hierarchy Table ($n = 1, 2, 3$)

All $n = 1, 2, 3$ reductions use exact $W(E_6) \wr S_n$ Wedderburn block-diagonalization (`27` vertices, `7` irreps in $V^2$ with `3` vertex `D`-irreps `[0, 1, 4]` of dims `1, 6, 20`), independently audited on the classical independent set $I_6^n$ (`k = 6, 36, 216`) across all 4 $S_k$-block families (`card_err <= 2.84e-14`, `min_eig >= -6.87e-15`).

| Relaxation on $G_{27}^{\boxtimes n}$ | $n = 1$ ($\alpha=6$, $\mathcal{H}=7$) | $n = 2$ ($\alpha=36$, $\mathcal{H}^2=49$) | $n = 3$ ($\alpha=216$, $\mathcal{H}^3=343$) | Asymptotic Rate Lower Bound | Source / Receipt |
|---|---:|---:|---:|---|---|
| **Haemers Rank Bound $\mathcal{H}_{\mathbb{R}}(G_{27})^n$** | `7.000000` | `49.000000` | `343.000000` | $\Theta(G_{27}) \le \mathbf{7}$ (`proved`) | Haemers (1979) |
| `Move 95` 6-block (`TRACIAL.md` uncoupled) | `7.000000` | `56.9660` (`7.5476`) | `505.23` (`7.9646`) | `>= 7.9646 > 7` (Haemers-blind) | Move 95 / Stage 34 |
| `FULL Parrilo K_2*` (Stage 34) | `6.000000` | `47.6318` (`6.9016`) | `354.1763` (cert `351.13`) | `>= 7.0549 > 7` (Haemers-blind) | Stage 34 `Thm 34-T1.4` |
| **NEW: Exact `NPA_2^{tr}` (unrestricted, non-comm)** | **`6.000000`** | **`45.3882`** (`6.7371`) | `>= 360.833` (via `Las_2 <= NPA_2^tr`) | `>= 7.1193 > 7` (Haemers-blind) | `t3_npa2tr_and_gibbs_audit.json` |
| **NEW: Exact `NPA_2^{tr,+}` (`y >= 0`, non-comm)** | **`6.000000`** | **`43.3708`** (`6.5856`) | `>= 360.833` | `>= 7.1193 > 7` (Haemers-blind) | `t3_npa2tr_and_gibbs_audit.json` |
| `FULL Las_2` (unconstrained commutative) | `6.000000` | `42.621132` (`6.5285`) | `360.8330` (cert `356.24`) | `>= 7.0889 > 7` (Haemers-blind) | `t3_gate0_g27_n12.json` / Stage 34 |
| **NEW: `Las_2^{card}` (`M_2 >= 0` + exact card eqs)** | **`6.000000`** | **`42.42826`** (`6.5137`) | **cert `>= 351`** (SCS `~355+`) | **`>= 7.0540 > 7` (Haemers-blind)** | `t3_g27_cube_cert_final.json` |
| **NEW: `SyncNPA_2^{std}` (`M_2` + `Std` + card eqs)** | **`6.000000`** | **`42.42826`** (`6.5137`) | **cert `>= 351`** (all `219 Std >= 0`) | **`>= 7.0540 > 7` (Haemers-blind)** | `t3_g27_cube_cert_final.json` |
| **NEW: FULL `SyncNPA_2^{comm}` (ALL 4 $S_k$-blocks)** | **`6.000000`** | **`42.42815`** (`6.5137`) | **cert `>= 351`** (**all `797/797 >= 0`**) | **`>= 7.0540 > 7` (Haemers-blind)** | `t3_g27_cube_cert_final.json` |
| **NEW: FULL `SyncNPA_2^{tr}` (non-comm coupled)** | **`6.000000`** | **`in [42.428, 45.388]`** | **`>= 351`** (`Thm T3.2` dominance) | **`>= 7.0540 > 7` (Haemers-blind)** | **Thm T3.2 + Thm T3.5** |

### 3.2 $G_{27}^1$ and $G_{27}^{\boxtimes 2}$ Exact Benchmarks & Non-Commutative Gap (`numerical`, dual-solver verified)
1. **$G_{27}^1$ (`n_las = 4`, `4` cardinality eqs = 0-DOF exact linear system):**
   - `Las_2^{card} = SyncNPA_2^{std} = SyncNPA_2^{comm} = 6.000000` exactly (`k=6.0: min_eig = -3.73e-14`; `k=6.001: min_eig = -1.50e-4`).
   - Exact non-commutative `NPA_2^{tr}(G_{27}^1)` (`9` cyclic non-comm orbits `{1:1, 2:1, 3:1, 4:6}`, `9` blocks): **`6.000000`** (`CLARABEL = 5.99999936 optimal`, `SCS = 6.00000000 optimal`), pinching `SyncNPA_2^{tr}(G_{27}^1) = 6` exactly.
2. **$G_{27}^{\boxtimes 2}$ (`n_las = 101`, `17` cardinality eqs, `188` blocks `M2:46, Std:54, B22:46, B211:42`):**
   - Unconstrained `FULL Las_2`: `42.621132` (`CLARABEL = 42.62113242`, `SCS = 42.62931630`), matching Stage 34 to 8 digits.
   - Exact cardinality drops $k^*$ by only `-0.193` (`-0.45%`): `Las_2^{card}` and `SyncNPA_2^{std}` bisect to `[42.428209, 42.428317]` (`root = 6.513694`), and FULL 4-block `SyncNPA_2^{comm}` bisects to `[42.428100, 42.428209]` (`root = 6.513686`) — confirming **Proposition T3.4** (`Std`, `B22`, `B211` add `< 0.0002` tightening!). Dual-solver feasible certified at `k = 42.420` (`CLARABEL = optimal`, `SCS = optimal`, all 4 families `min_eig >= -7.40e-10`); infeasible certified at `k = 42.450` in `CLARABEL` (`infeasible`, `min_t = 2.01e-8`).
   - **First-ever exact non-commutative `NPA_2^{tr}(G_{27}^{\boxtimes 2})`** (`404` cyclic dihedral orbits `{1:1, 2:3, 3:12, 4:388}`, `54` Wedderburn blocks over `D, I+, I-`):
     - Unrestricted (`-y_1 <= y <= y_1` exact tracial Hölder box; lengths 1–2 $\ge 0$, lengths 3–4 signed): **`45.3882`** (`CLARABEL = 45.388177`, `SCS = 45.390602`, `root = 6.737075`, **`+2.767` / `+6.49%` above commutative `Las_2`**!), attaining genuinely negative length-4 tracial words (`min_y = -1.92e-4`).
     - Non-negative variant (`NPA_2^{tr,+}`, forcing all length-3,4 words $\ge 0$): **`43.3708`** (`CLARABEL = 43.370766 optimal`, `SCS = 43.404566`, `root = 6.585648`), cleanly separating the `+0.750` non-commuting positive lift from the `+2.017` signed-word lift.

### 3.3 Decisive $G_{27}^{\boxtimes 3}$ Witness & All-797-Block Hypergeometric-Thinning Strict-PD Certificate (`Thm T3.5`)

On $G_{27}^{\boxtimes 3}$ (`19,683` vertices, `5,195` degree-4 orbits, `606,003` valid factor-orbit triples, `92` exact cardinality equations, **`797` Wedderburn blocks**: `195 M2` max dim `150`, `195 B22` max dim `149`, `188 B211` max dim `130`, `219 Std` max dim `279`):

1. **Stage A — Pure-Feasibility `SCS` (`MKL-PARDISO`) Solves on `wick`** ([`t3_wick_g27_cube_sync2.py`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2027-01-02_move152-blueprint-execution-h1-h2-omega4-h3g27-multiframe/scripts/t3_wick_g27_cube_sync2.py), [`t3_g27_cube_sync2.json`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2027-01-02_move152-blueprint-execution-h1-h2-omega4-h3g27-multiframe/data/t3_g27_cube_sync2.json)):
   Solving pure feasibility of `Las_2^{card}(G_{27}^{\boxtimes 3}, k)` (`A = (53788, 5195)`, `nnz = 17,004,271`, `<= 4 CPUs`) at $k = 344, 352, 355$ found approximate feasible moments at all three values (`res_pri = 6.96e-6, 5.03e-6, 2.05e-5`; `gap <= 1.74e-9`; `card_err_proj <= 5.68e-14`), with ALL 602 non-trivial $S_k$-blocks (`B22, B211, Std`) **already passing to `>= -2.9e-17` (`0` negative blocks)** at every $k \in \{344, 352, 355\}$ and only tiny `-1.2e-6` to `-2.4e-5` residual on `M2` from stopping at `3000` iterations.
2. **Stage B — Exact Hypergeometric Thinning Strict-PD Certification** ([`t3_wick_certify_g27_cube_subsampling.py`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2027-01-02_move152-blueprint-execution-h1-h2-omega4-h3g27-multiframe/scripts/t3_wick_certify_g27_cube_subsampling.py), [`t3_g27_cube_cert_final.json`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2027-01-02_move152-blueprint-execution-h1-h2-omega4-h3g27-multiframe/data/t3_g27_cube_cert_final.json)):
   Applying **Theorem T3.3** to `y_g27cube_k352.npy` (`k_hi = 352 -> k_lo in {344, 348, 350, 351}`), lifting boundary zeros to a strict floor (`1e-11` / `1e-12`), and projecting onto the exact 92 cardinality equations produces **four strict all-797-block certificates** with **ZERO negative blocks** and a **$> 10^7\times$ spectral gap** above the exact cardinality nullspace:

| Certified Integer $k_0$ on $G_{27}^{\boxtimes 3}$ | Cube Root $k_0^{1/3}$ (vs $\mathcal{H}=7$) | $\min_v y_v$ (strictly $>0$) | Max Card Err (`92` eqs) | Worst Rel $\lambda_{\min}$ (`797` blks) | `M2` $\lambda_{\min}^{+}$ (`195` blks) | `Std` $\lambda_{\min}^{+}$ (`219` blks) | `B22` / `B211` $\lambda_{\min}^{+}$ (`383` blks) | Neg Blks (`<-1e-11`) | Exact Null Dim (`[0,1,4]` only) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| **`k = 344`** | **`7.006796 > 7`** | `+9.79e-12` | `1.73e-17` | `-2.51e-16` | **`+1.195e-05`** | `+8.127e-05` | `+5.545e-04` / `+5.568e-04` | **`0 / 797`** | `11+10+10+9 = 40` (**EXACT**) |
| **`k = 348`** | **`7.033850 > 7`** | `+9.79e-12` | `1.11e-16` | `-2.65e-16` | **`+6.110e-06`** | `+7.500e-05` | `+5.676e-04` / `+5.699e-04` | **`0 / 797`** | `11+10+10+9 = 40` (**EXACT**) |
| **`k = 350`** | **`7.047299 > 7`** | `+9.79e-12` | `4.44e-16` | `-2.21e-16` | **`+2.788e-06`** | `+7.161e-05` | `+5.742e-04` / `+5.765e-04` | **`0 / 797`** | `11+10+10+9 = 40` (**EXACT**) |
| **`k = 351`** | **`7.054004 > 7`** | `+9.77e-13` | `5.55e-17` | `-2.30e-16` | **`+8.032e-07`** | `+6.985e-05` | `+5.775e-04` / `+5.798e-04` | **`0 / 797`** | `11+10+10+9 = 40` (**EXACT**) |

**Exact Structural Nullspace Accounting:** Every single near-zero eigenvalue (`|ev| <= 1.31e-14`) across all 797 blocks lies **exclusively** in the $\binom{3+3-1}{3} = 10$ triples `(c1, c2, c3)` drawn from the three vertex (`D`-sector) irreps of $W(E_6)$ (`v_irreps = [0, 1, 4]`, dimensions `1, 6, 20`):
- `M2`: exact `null_dim = 11` (`2` in `(0,0,0)` from $\sum_v X_v = k$ and $X_u(\sum_{v\neq u} X_v - (k-1)) = 0$, plus `1` in each of the other `9` vertex triples);
- `Std` and `B22`: exact `null_dim = 10` (`1` per vertex triple from $\sum_v y_{\{u,v,\dots\}} = (k-m) y_{\{u,\dots\}}$);
- `B211`: exact `null_dim = 9` (`(0,0,0)` has no antisymmetric `I-` sector).

Because these 40 vectors are **exact algebraic nullvectors** forced identically by the 92 cardinality equations `A_eq(k_0) y = b_eq(k_0)` (which hold to `<= 4.44e-16`), and EVERY orthogonal eigenvalue across all 797 blocks exceeds `+8.032e-7` at $k_0 = 351$ (`+1.195e-5` at $k_0 = 344$) — more than **`10^7×` to `10^8×`** above float64 Wedderburn-basis evaluation error (`~2e-14 ||M||_F`) — Weyl's inequality certifies **unconditional PSD of all 797 blocks** modulo float64 basis precision (matching Stage 34 `Thm 34-T1.4`'s exact epistemic bar, upgradeable to pure-kernel `computer-assisted (exact)` via a rational $W(E_6)$ basis).

### 3.4 Theorem T3.5 (`proved` algebra + `numerical` [certified strict-PD witness]): All-$n$ Haemers-Blindness of Level-2 Coupled-Anchor Synchronous Tracial NPA

Combining **Theorem T3.1**, **Theorem T3.2**, and the certified integer $k_0 = 351$ witness of §3.3 on $G_{27}^{\boxtimes 3}$:
$$\liminf_{n \to \infty} \mathrm{NPA}_2^{\mathrm{tr}}(G_{27}^{\boxtimes n})^{1/n} \;\ge\; \liminf_{n \to \infty} \mathrm{SyncNPA}_2^{\mathrm{tr}}(G_{27}^{\boxtimes n})^{1/n} \;\ge\; \liminf_{n \to \infty} \mathrm{SyncNPA}_2^{\mathrm{comm}}(G_{27}^{\boxtimes n})^{1/n} \;\ge\; 351^{1/3} = \mathbf{7.05400406\dots} \;>\; 7 \;\ge\; \Theta(G_{27}).$$
*(Epistemic tag: `proved` conditional on the certified float64 $k_0 = 351$ strict-PD witness, conservatively tagged `numerical` pending rational $W(E_6)$ basis certification.)* $\square$

---

## §4. Structural Implications for `B49` / `S2` & Exact Boundary of Surviving Escapes

1. **What Track 3 Permanently Closes:**
   - **ALL** fixed-level-2 coupled-anchor synchronous tracial SDP relaxations (`Las_2^{card}`, `SyncNPA_2^{std}`, `SyncNPA_2^{comm}`, `SyncNPA_2^{tr}`, `NPA_2^{tr}`) are **Haemers-blind on $G_{27}^{\boxtimes n}$** (`>= 7.0540 > 7`).
   - Adding $k$-slot synchronous coupling and exact cardinality equations (`B49`'s exact Level-2 escape clause) tightens unconstrained `Las_2` by only `~0.45%` (`42.621 -> 42.428` at $n=2$, `360.83 -> >= 351` at $n=3$), with **Proposition T3.4** proving why all three non-trivial $S_k$-isotypic blocks become asymptotically slack at large $k$.
   - Even though coupled anchors **do** break the `TRACIAL.md` / `LOCALIZERS.md` flat pair-kernel witness (§2), non-flat fiber-spiked pseudo-moments survive cleanly inside full coupled-anchor `SyncNPA_2^{comm}` at $k = 351 > 343$.
2. **Exact Boundary of What Remains Open:**
   - **Level $r \ge 3$ (degree-3 words $E_{i,u} E_{j,v} E_{l,w}$, degree-6 moments):** Haemers' rank-7 bound on $G_{27}$ encodes algebraic rank-7 / $8 \times 8$-minor obstructions that degree-4 moments cannot see. Whether `Las_3` / `SyncNPA_3^{tr}` breaks $7$ on $G_{27}^{\boxtimes n}$ remains formally open (the first tractable probe would be `Las_3(G_{27}^{\boxtimes 2})` on `729` vertices, NOT $G_{27}^{\boxtimes 3}$).
   - **Non-moment / algebraic-invariant frameworks:** Because fixed-level-2 moment/tracial hierarchies are now completely sealed as Haemers-blind on $G_{27}$, the live asymptotic upper-bound doors for $\Theta(C_7)$ remain the **algebraic / geometric / spectral-spectrum invariants** directly sensitive to Haemers rank (Track 1 `H1` polynomial/rank lifts, Track 2 `H2` Strassen spectrum / $\Phi_s$, and Track 4 `H3` Kempf–Ness / invariant-theoretic rank barriers).

---

## §5. Artifact, Verification & Hygiene Ledger

| Artifact Path | Purpose | Verification & Hygiene |
|---|---|---|
| [`scripts/t3_gate0_g27_coupled_tracial.py`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2027-01-02_move152-blueprint-execution-h1-h2-omega4-h3g27-multiframe/scripts/t3_gate0_g27_coupled_tracial.py) | Exact $W(E_6)\wr S_n$ builder & dual-solver (`CLARABEL` + `SCS`) for $G_{27}^{1,2}$ `Las_2`, `Las_2^{card}`, `SyncNPA_2^{std}`, `SyncNPA_2^{comm}` | Ran clean under `-B -W error`, single-threaded; audited on $I_6^{1,2}$ (`err <= 2.8e-17`) |
| [`scripts/t3_npa2tr_and_gibbs_audit.py`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2027-01-02_move152-blueprint-execution-h1-h2-omega4-h3g27-multiframe/scripts/t3_npa2tr_and_gibbs_audit.py) | (1) Exact $S_k$-isotypic audit on $K_6^c, k=5$; (2) verbatim `LOCALIZERS.md` $r=4$ $C_7^{\boxtimes 2}$ breakdown; (3) exact non-comm `NPA_2^{tr}(G_{27}^{1,2})` | Ran clean under `-B -W error`, single-threaded; `CLARABEL` + `SCS` verified |
| [`scripts/t3_wick_g27_cube_sync2.py`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2027-01-02_move152-blueprint-execution-h1-h2-omega4-h3g27-multiframe/scripts/t3_wick_g27_cube_sync2.py) | `wick` $G_{27}^{\boxtimes 3}$ `Las_2^{card}` pure-feasibility solver (`MKL-PARDISO`, `<=4 CPUs`) + streaming 797-block evaluator | Audited on $I_6^3$ (`min_eig >= -6.87e-15`), solved $k=344,352,355$ |
| [`scripts/t3_wick_certify_g27_cube_subsampling.py`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2027-01-02_move152-blueprint-execution-h1-h2-omega4-h3g27-multiframe/scripts/t3_wick_certify_g27_cube_subsampling.py) | Exact hypergeometric thinning + exact affine card projection + full 797-block spectral & nullspace audit | Certified `PASS!!` at $k = 344, 348, 350, 351$ (`0 / 797` neg blocks) |
| [`data/t3_gate0_g27_n12.json`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2027-01-02_move152-blueprint-execution-h1-h2-omega4-h3g27-multiframe/data/t3_gate0_g27_n12.json) (`3.3 KB`) | $G_{27}^{1,2}$ dual-solver receipt | Compact JSON, verified |
| [`data/t3_npa2tr_and_gibbs_audit.json`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2027-01-02_move152-blueprint-execution-h1-h2-omega4-h3g27-multiframe/data/t3_npa2tr_and_gibbs_audit.json) (`6.7 KB`) | $S_k$-isotypic, $C_7^{\boxtimes 2}$ Gibbs, & `NPA_2^{tr}(G_{27}^{1,2})` receipt | Compact JSON, verified |
| [`data/t3_g27_cube_sync2.json`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2027-01-02_move152-blueprint-execution-h1-h2-omega4-h3g27-multiframe/data/t3_g27_cube_sync2.json) (`4.9 KB`) | $G_{27}^{\boxtimes 3}$ `SCS` $k=344,352,355$ receipt | Compact JSON, verified |
| [`data/t3_g27_cube_cert_final.json`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2027-01-02_move152-blueprint-execution-h1-h2-omega4-h3g27-multiframe/data/t3_g27_cube_cert_final.json) (`53 KB`) | $G_{27}^{\boxtimes 3}$ strict 797-block certificates ($k=344,348,350,351$) | Compact JSON, verified |

**Remote Hygiene:** `wick:/home/callard/shannon/scratch/move152_t3/` emptied completely (zero `.npy`, `.json`, or temporary binaries remaining; zero running processes; zero tracked files touched on `wick`).

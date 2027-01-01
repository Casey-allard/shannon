# Move 124 — Odd-Cycle Compatibility Slack Invariant $\sigma_{\mathrm{odd}}(G)$ & Exact All-$p$ Phase Laws

_Date: 2027-01-01 UTC · Status: verified (`PASS`, `-W error`, single-threaded local Mac) · Corridor unchanged: `3.258858884021 < Theta(C_7) <= 3.3176672073940954`._

## 0. Motivation & Exact Definitions

Move 123 observed exact `3`-factor cross-cycle independence numbers: `C_5^2 ⊠ C_11 = 25` (`0` synergy), `C_5 ⊠ C_7 ⊠ C_9 = 30` (`+2`), and `C_5 ⊠ C_7 ⊠ C_11 = 37` (`+2`). This move introduces and systematically computes a unified cross-cycle invariant governing $\alpha(G \boxtimes C_p)$ for **every odd integer $p \ge 3$ simultaneously**.

For any finite simple graph $G$ with independence number $\alpha = \alpha(G)$:
- The **independent-set compatibility graph** $\mathcal{I}(G)$ has vertex set all independent sets $A \subseteq V(G)$ (including $\emptyset$), with an undirected edge $A \sim B$ (including the self-loop $\emptyset \sim \emptyset$) iff $A \sqcup B$ is an independent set of $G$ (disjoint with no edges between them).
- Each edge $e = (A, B)$ carries nonnegative integer **slack**
  $$s(A, B) \;:=\; \alpha(G) - |A| - |B| \;\ge\; 0.$$
- For any odd integer $p \ge 1$, define the **length-$p$ odd-cycle slack**
  $$\sigma_p(G) \;:=\; \min\Big\{\sum_{j=0}^{p-1} s(S_j, S_{j+1}) \;:\; (S_0,\dots,S_{p-1}) \text{ closed walk of length } p \text{ in } \mathcal{I}(G)\Big\},$$
  and the **global odd-cycle compatibility slack invariant**
  $$\sigma_{\mathrm{odd}}(G) \;:=\; \min_{p \ge 1 \text{ odd}} \sigma_p(G) \;\in\; \{0, 1, \dots, \alpha(G)\}.$$
- When $\alpha(G)$ is even, the **middle-layer zero-slack graph** $\mathcal{M}(G)$ is the subgraph of $\mathcal{I}(G)$ on independent sets of size $\alpha/2$ with slack-$0$ edges ($|A \sqcup B| = \alpha$).

## 1. Theorem 124.1 — Duality, Parity Law, Middle-Layer Odd Girth & Stabilization (`proved (written)`)

For every finite simple graph $G$ and every odd integer $p \ge 1$:

1. **Exact duality:** An independent set $I$ of $G \boxtimes C_p$ ($p \ge 3$) is precisely a closed walk $(S_0,\dots,S_{p-1})$ of length $p$ in $\mathcal{I}(G)$ with $|I| = \sum_{j=0}^{p-1} |S_j|$. Summing $s(S_j, S_{j+1}) = \alpha - |S_j| - |S_{j+1}|$ gives
   $$\alpha(G \boxtimes C_p) \;=\; \frac{p\,\alpha(G) - \sigma_p(G)}{2} \;\le\; \frac{p\,\alpha(G) - \sigma_{\mathrm{odd}}(G)}{2}.$$
2. **Parity & ceiling:** $\sigma_p(G) \equiv \sigma_{\mathrm{odd}}(G) \equiv \alpha(G) \pmod 2$, and $0 \le \sigma_{\mathrm{odd}}(G) \le \alpha(G)$ (witnessed by the length-$1$ loop $\emptyset \sim \emptyset$ of slack $\alpha(G)$).
3. **Middle-layer odd-girth criterion:** $\sigma_{\mathrm{odd}}(G) = 0$ if and only if $\alpha(G)$ is even and $\mathcal{M}(G)$ is non-bipartite. Moreover, the smallest odd $p$ attaining $\sigma_p(G) = 0$ is the exact odd girth of $\mathcal{M}(G)$.
   *Proof:* Along any slack-$0$ closed walk, $|S_j| + |S_{j+1}| = \alpha$ forces sizes to alternate between $r$ and $\alpha - r$. An odd cycle forces $r = \alpha - r$, so $\alpha$ is even and every vertex lies in $\mathcal{M}(G)$. $\square$
4. **Stabilization Lemma:** If an optimal odd closed walk $(S_0,\dots,S_{p_0-1})$ of slack $\sigma_{\mathrm{odd}}(G)$ contains a vertex $S_j$ incident to any slack-$0$ edge $(S_j, B)$ in $\mathcal{I}(G)$, then inserting $B \to S_j$ yields a walk of length $p_0 + 2$ with identical slack. Hence $\sigma_p(G) = \sigma_{\mathrm{odd}}(G)$ for **all odd $p \ge p_0$**.
5. **Single-cycle & circular-clique baseline** (verified in [`checks/check_track1_sigma_odd_atlas.py`](checks/check_track1_sigma_odd_atlas.py)):

| Graph | $n$ | $\alpha$ | $\|\mathcal{I}(G)\|$ | $\sigma_{\mathrm{odd}}$ | $p_0$ | Witness fiber sizes | Stab. edge |
| :--- | ---: | ---: | ---: | ---: | ---: | :--- | :--- |
| $C_5$ | 5 | 2 | 11 | **0** | 5 | `[1,1,1,1,1]` | `(1,1)` |
| $C_7$ | 7 | 3 | 29 | **1** | 5 | `[1,2,1,2,1]` | `(1,2)` |
| $C_9$ | 9 | 4 | 76 | **0** | 9 | `[2,2,2,2,2,2,2,2,2]` | `(2,2)` |
| $C_{11}$ | 11 | 5 | 199 | **1** | 9 | `[2,3,2,3,2,3,2,3,2]` | `(2,3)` |
| $C_{13}$ | 13 | 6 | 521 | **0** | 13 | `[3,...,3]` (13) | `(3,3)` |
| $E_{10/3}$ | 10 | 3 | 46 | **1** | 7 | `[1,2,1,2,1,2,1]` | `(1,2)` |
| $E_{11/4}$ | 11 | 2 | 34 | **0** | 5 | `[1,1,1,1,1]` | `(1,1)` |
| $E_{11/3}$ | 11 | 3 | 67 | **1** | 5 | `[1,2,1,2,1]` | `(1,2)` |
| $E_{17/4}$ | 17 | 4 | 239 | **0** | 17 | `[2,...,2]` (17) | `(2,2)` |
| $P_{13}$ | 13 | 3 | 79 | **1** | 5 | `[1,2,1,2,1]` | `(1,2)` |
| $P_{17}$ | 17 | 3 | 154 | **1** | 5 | `[1,2,1,2,1]` | `(1,2)` |

Single odd cycles $C_q$, circular cliques, and Paley graphs $P_{13}, P_{17}$ all achieve minimal possible slack $\sigma_{\mathrm{odd}} \in \{0, 1\}$.

## 2. Theorem 124.2 — Infinite-Family Zero-Synergy Rigidity (`proved (written)` + `computer-assisted (exact arithmetic)`)

In sharp contrast to single odd cycles, taking a single strong product or strongly regular graph can lock $\sigma_{\mathrm{odd}}(G)$ at or near its maximum $\alpha(G)$, imposing permanent integer deficits below $\lfloor \vartheta(G)\vartheta(C_p)\rfloor$ for **all odd $p \to \infty$**:

### 2(a). $C_5^{\boxtimes 2}$ Universal Zero-Synergy Rigidity
$$\mathbf{\sigma_{\mathrm{odd}}(C_5^{\boxtimes 2}) \;=\; 5 \;=\; \alpha(C_5^{\boxtimes 2}) \implies \alpha(C_5^{\boxtimes 2} \boxtimes C_p) \;=\; 5\cdot\frac{p - 1}{2} \quad \forall\,\text{odd } p \ge 3.}$$
- Certified by exhaustive 2-layer parity Dijkstra over all `1,411` independent sets of $C_5^{\boxtimes 2}$ (`check_track1_sigma_odd_atlas.py` §2, `5.58s`).
- Independently confirmed by exact `17`-orbit DP for all odd $p \in \{3, 5, 7, 9, 11, 13, 15, 17, 19, 21\}$: `[5, 10, 15, 20, 25, 30, 35, 40, 45, 50]` (strictly below `floor(5*vt(C_p)) = [5, 11, 16, 21, 26, 32, 37, 42, 47, 52]` for **all odd $p \ge 5$**, and by `2` for all odd $p \ge 13$).
- Slack-$0$ component census (zero-computer structural certificate for $\sigma_{\mathrm{odd}} \ge 3$): `100` isolated `K_2` `(2,3)` edges, `25` `P_3` `(1,4)` stars, and `1` `K_{1,10}` `(0,5)` star. The shortest nonempty odd closed walk has slack `5`, length `3`, sizes `[1, 3, 1]`.
- Immediately resolves `C_5^2 ⊠ C_5 = 10`, `C_5^2 ⊠ C_7 = 15` (also `C_5 ⊠ C_7 ⊠ C_5 = 15`!), `C_5^2 ⊠ C_11 = 25`, and every higher odd $p$ in one theorem.

### 2(b). Triangle-Unique $\alpha = 3$ Rigidity (`K_3 □ K_3`-bar, Schläfli $\overline{G_{27}}$)
**Zero-computer proof:** Let $G$ have $\alpha(G) = 3$ such that every $2$-IS lies in a **unique** $3$-IS. Suppose an odd closed walk $W$ in $\mathcal{I}(G)$ has total slack $\sigma < 3$. By parity, $\sigma = 1$, so $W$ contains exactly one edge $e = (A, B)$ of slack $1$ and every other edge has slack $0$. In $\mathcal{I}(G)$, slack-$0$ edges connect $(0, 3)$ and $(1, 2)$ only. Since each $2$-IS sits in a unique $3$-IS, each $2$-IS has degree $1$ in the slack-$0$ graph, so every connected component of the slack-$0$ subgraph on $\{1, 2\}$ is a star centered at a single $1$-IS $\{x\}$ (and $\{0, 3\}$ is a separate star centered at $\emptyset$). Therefore a slack-$0$ path between two $1$-ISs exists only if they are identical, and between two $2$-ISs only if they share a common $1$-IS neighbor $\{x\}$ (i.e., lie inside the same unique $3$-IS). The unique slack-$1$ edge $(A, B)$ has $|A| + |B| = 2$, so either:
- $(A, B) = (\{x\}, \{y\})$ with $x \neq y$, which lie in **distinct** $\{1,2\}$-stars (no slack-$0$ return path exists); or
- $(A, B) = (\emptyset, \{u, v\})$, whose endpoints lie in **distinct** components ($\{0,3\}$ vs $\{1,2\}$; no slack-$0$ return path exists).
In both cases no odd closed walk of slack $1$ exists, so $\sigma_{\mathrm{odd}}(G) = 3$, and
$$\mathbf{\alpha(G \boxtimes C_p) \;=\; 3\cdot\frac{p - 1}{2} \quad \forall\,\text{odd } p \ge 3.}$$
- Verified on $\overline{K_3 \square K_3}$ (`9v`, `|I|=34`, `6` `3`-ISs, `unique_tri=True`, `sigma_odd=3`) and the Schläfli graph $\overline{G_{27}}$ (`27v`, `SRG(27,16,10,8)`, `|I|=208`, `45` `3`-ISs, `unique_tri=True`, `sigma_odd=3`). Exact DP confirms `[3, 6, 9, 12, 15, 18, 21]` for odd $p = 3..15$, strictly beating $\lfloor 3\vartheta(C_p)\rfloor$ for all odd $p \ge 9$ ($3\vartheta(C_9) = 13.080 > 13 > 12$).

### 2(c). $G_{27}$ Exact Rigidity (`SRG(27,10,1,5)`, $\alpha = 6$)
$$\mathbf{\sigma_{\mathrm{odd}}(G_{27}) \;=\; 4 \implies \alpha(G_{27} \boxtimes C_p) \;=\; 3p - 2 \quad \forall\,\text{odd } p \ge 5.}$$
- IS histogram: `{0:1, 1:27, 2:216, 3:720, 4:1080, 5:648, 6:72}` (`2,764` total); `100%` of `2`- and `3`-ISs lie in at least one `6`-IS.
- Full slack-$0$ graph (`364` components) is bipartite (`sigma_odd != 0`); both Case A (`(2,2)` slack-2) and Case B (`(2,3)+(2,3)` slack-1) have `0` hits.
- Exhaustive 2-layer parity Dijkstra (`d <= 2`, edges of slack `<= 2`) from **all `244` ISs of size `<= 2`** finds zero odd closed walks of slack `<= 2` (by parity + middle-layer bipartiteness, every odd closed walk of slack `< 4` must visit at least one IS of size `<= 2`).
- Verified explicit **`13`-IS in $G_{27} \boxtimes C_5$** (`sizes=[2,4,1,4,2]`, stabilization edge `(2,4)`), strictly beating $\lfloor 6\vartheta(C_p)\rfloor$ for all odd $p \ge 9$ (`(9,25,26), (11,31,32), (13,37,38), (15,43,44)`).

## 3. Theorem 124.3 — Complete All-$p$ Phase Diagrams & Hidden Large-$p$ Transitions (`computer-assisted (exact arithmetic)`)

Verified in [`checks/check_track2_c5c7_c7sq_phase_diagrams.py`](checks/check_track2_c5c7_c7sq_phase_diagrams.py) (`PASS`, `4.73s`). Every phase boundary uses **exact** vertex-transitivity of $\mathbb{Z}_{n_1} \times \mathbb{Z}_{n_2}$ (explicitly verified in-script) and independently verified bitmask witnesses with stabilization edges.

| Host $G$ | $\alpha$ | Exact all-$p$ phase law for $\alpha(G \boxtimes C_p)$ (odd $p \ge 3$) | Key transition witness (verified) |
| :--- | ---: | :--- | :--- |
| **`C_5 ⊠ C_7`** | 7 | `p=3: 7` · `p=5: 15` (slack `5`, Thm 124.2(a)) · `p∈{7,9,11}: (7p-3)/2` (`23, 30, 37`, slack `3`) · **`p≥13: (7p-1)/2` (`45, 52, ...`, slack `1`)** | `p=13`: `45`-IS `[3,4,3,4,3,4,3,4,3,4,3,4,3]`, `z=12` (exhaustive over all `420` undirected / `840` directed `w1` edges) |
| **`C_7 ⊠ C_7`** | 10 | `p=3: 10` · `p∈{5,7}: 5p-2` (`23, 33`, slack `4`) · **`p∈{9..19}: 5p-1` (`44..94`, slack `2`)** · **`p≥21: 5p` (`105, 115, ...`, slack `0`)** | `p=9`: `44`-IS `[4,6,4,6,4,6,4,6,4]`, `z=8`; `p=21`: `105`-IS `[5,...,5]`, `z=21` (exhaustive odd girth of $\mathcal{M}(C_7^{\boxtimes 2})$ across all `6` non-bipartite comps `[2352,2352,1225,1225,245,245]`) |
| **`C_5 ⊠ E_{11/4}`** | 5 | `σ_odd = 1` · **`p≥9: (5p-1)/2` (`22, 27, ...`, slack `1`)** | `p=9`: `22`-IS `[2,3,2,3,2,3,2,3,2]`, `z=8` (exhaustive over all `112` bit-0 `w1` hits) |
| **`C_5 ⊠ E_{10/3}`** | 6 | `σ_odd = 0` · **`p≥5: 3p` (`15, 18, ...`, slack `0`)** | `p=5`: `15`-IS `[3,3,3,3,3]`, `z=5` (exhaustive on `nb_comps=[5750]`) |

*Note on $C_7^{\boxtimes 2}$ at $p = 7$:* Track 2 exhaustively verifies zero bit-0 Case A `(4,4)` slack-2 odd cycles of length $\le 7$ (`1,524` unique `A` starts), while the certified exact independence number $\alpha(C_7^{\boxtimes 3}) = 33$ (`33 = (7\cdot 10 - 4)/2`) excludes **all** slack-$\le 2$ odd walks of length $\le 7$ (including Case B `(4,5)+(4,5)` and `(3,6)`). Also note the sharp circular-clique contrast: replacing $C_7$ by its quadratic bridge $E_{10/3}$ collapses the transition threshold for hitting $\lfloor p\,\alpha(C_5 \boxtimes H)/2\rfloor$ from **`p = 13`** (still slack `1`) all the way down to **`p = 5`** (slack **`0`**!).

*Correction noted:* The Move 124 draft plan briefly listed `p = 5` for `C_5 ⊠ C_7` as `16`; exact verification caught immediately that $C_5 \boxtimes C_7 \boxtimes C_5 \cong C_5^{\boxtimes 2} \boxtimes C_7$ has independence number **`15`** (slack `5`) by Theorem 124.2(a).

## 4. Proposition 124.4 — Fixed-Length-7 Slack Diagnostic & Honest Scope Boundary for $\Theta(C_7)$

For $G = C_7^{\boxtimes d}$, $\alpha(C_7^{\boxtimes (d+1)}) = \frac{7\alpha_d - \sigma_7(C_7^{\boxtimes d})}{2}$, so beating Lovász's per-step ratio $\vartheta(C_7)$ requires $\sigma_7(C_7^{\boxtimes d})/\alpha_d < 7 - 2\vartheta(C_7) = 0.3646655852$:

| $d$ | $\alpha_d$ | $\alpha_{d+1}$ | $\sigma_7(C_7^{\boxtimes d})$ | $\sigma_7 / \alpha_d$ | vs $7 - 2\vartheta(C_7)$ |
| ---: | ---: | ---: | ---: | ---: | :--- |
| 0 | 1 | 3 | 1 | `1.000000` | above (deficit) |
| 1 | 3 | 10 | 1 | `0.333333` | **below (beats)** |
| 2 | 10 | 33 | 4 | `0.400000` | above (deficit) |
| 3 | 33 | 108 | 15 | `0.454545` | above (deficit) |
| 4 | 108 | 367 | 22 | `0.203704` | **below (beats)** |

**Scope boundary:** Because $\alpha(G \boxtimes C_p)/p \to \alpha(G)/2$ as $p \to \infty$, $\sigma_{\mathrm{odd}}(G)$ measures an additive $O(1)$ topological parity defect for chaining fibers of a fixed $G$ around a single odd cycle $C_p$, **not** a multiplicative rate gap on $\Theta(C_7)$. The corridor `3.258858884021 < Theta(C_7) <= 3.3176672073940954` is unchanged. What Move 124 *does* prove is a clean, exact mechanism explaining **why** fixed-length odd-cycle gluing exhibits hidden delayed phase transitions (`p = 13` for `C_5 ⊠ C_7`, `p = 9` and `p = 21` for `C_7^{\boxtimes 2}`) and **why** `C_5^2`, `G_27`, and triangle-unique $\alpha = 3$ graphs suffer permanent all-$p$ zero-synergy rigidity.

## 5. Reproduction

```bash
CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  PYTHONDONTWRITEBYTECODE=1 python3 -B -W error \
  research/08_open_exploration/2027-01-01_move124-odd-cycle-slack-invariant-and-all-p-phase-laws/checks/check_track1_sigma_odd_atlas.py
CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  PYTHONDONTWRITEBYTECODE=1 python3 -B -W error \
  research/08_open_exploration/2027-01-01_move124-odd-cycle-slack-invariant-and-all-p-phase-laws/checks/check_track2_c5c7_c7sq_phase_diagrams.py
```

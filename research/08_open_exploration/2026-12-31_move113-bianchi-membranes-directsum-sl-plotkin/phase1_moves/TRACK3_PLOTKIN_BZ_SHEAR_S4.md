# Move 113 Track 3 (`S4` Lower) — Recursive Multi-Scale Nonlinear Plotkin / Blokh–Zyablov Shear-Doubling on $(\mathbb{R}/3.5\mathbb{Z})^n$

**Campaign:** Move 113 (`2026-12-31_move113-bianchi-membranes-directsum-sl-plotkin`) · **Baseline Commit:** `37d5b3be8ada7072bc632b28751b10f4e14fda31`
**Corridor (UNCHANGED):** $3.258858884021 < \Theta(C_7) \le \vartheta(C_7) = \frac{7\cos(\pi/7)}{1+\cos(\pi/7)} = 3.3176672073940954$. Both $\Theta(C_7) < \vartheta(C_7)$ and $\Theta(C_7) = \vartheta(C_7)$ remain **open**.
**Standalone Verifier:** [`checks/check_track3_plotkin_bz_shear.py`](../checks/check_track3_plotkin_bz_shear.py) $\to$ [`data/track3_plotkin_bz_shear.json`](../data/track3_plotkin_bz_shear.json) (`PASS`, single-threaded `python3 -B -W error`, dense `float64` cap `N <= 500`, sparse tuple / vectorized / exact `Fraction` verification, zero `multiprocessing`/`sympy`/`ortools`).

---

## 0. Prior-Art Lookup, Broken Assumptions, Implication, & `agy` Council Synthesis

### 0.1 Prior-Art Diagnostic (`atlas_query.py` & `archive_search.py`)
- **`atlas_query.py --open-seams` & `--search`:** Audited `S4` (packing / lower bound) and closed buckets `B48`/`B56`/`B57` (small-quotient & partial-coset ceilings), `B105` (balanced component types), `B131`, `B185`.
- **`archive_search.py` (`Plotkin Blokh-Zyablov shear Keller void NonPerronBarrier coset doubling`):** Retrieved `ShannonC7/NonPerronBarrier.lean` (no finite nonnegative integer transfer matrix hits $\vartheta_7^d$), Stage 13 `pos1_e5.md` (discrete symplectic Feistel shear $\Phi(x_R, x_S) = (x_R + f(x_S) \bmod 7, x_S)$), Stage 36 `BEAT1_T36_2_APERIODIC_GAIN_AND_TORUS.md` (`Thm T36-2.4` zero-cavity lock of period-2 Mackey/BHMN shifts), Move 108 `TRACKC_ASYMPTOTIC_CONSTRUCTIONS.md` (`C1` torus collapse, `C3` $k=2$ $C_5^{\boxtimes 2}$-gluing), and Move 112 `TRACK3_TUNNELING_7CHAIN_S4.md` (`M112.T3.4` fixed-support shift saturation & 7-sheet cavity-port threshold $b/a \ge 0.258859$).
- **Closed Buckets & Hidden Assumptions Broken (One Sentence):**
  Move 113 Track 3 breaks **`NonPerronBarrier.lean` & `Thm T36-2.4` / `M112.T3.4`** (which ruled out finite-state integer transfer matrices, period-2 Keller cube shifts, and fixed-support shift chains) by formulating and testing nonlinear, diverging-correlation-length ($L_{\mathrm{corr}}(2^k d_0) = 2^k d_0 \to \infty$) recursive Plotkin / Blokh–Zyablov shear-doublings, asymmetric multilevel coset bridges, and continuous torus $(\mathbb{R}/3.5\mathbb{Z})^{2d_0}$ superlattice/torsion packings.

### 0.2 Implication Challenge to $\Theta(C_7)$
- **Quantifiers & Exact Rate After All Costs:**
  - *Positive branch:* Any scale-invariant recursive doubling tower $M_{k+1} = \gamma_k M_k^2$ at $d_k = 2^k d_0$ achieves asymptotic rate $\log R_\infty = \frac{\log M_0}{d_0} + \sum_{k=0}^\infty \frac{\log \gamma_k}{2^{k+1} d_0}$ with zero wrapping overhead; beating Ocean (`3.258858884021`) requires $\gamma_* > R_{\mathrm{Ocean}}^{d_0}/M_0$ (`1.062016` at $d_0=2$, `1.048776` at $d_0=3$, `1.044332` at $d_0=4$, `1.001525` at $d_0=5$), or an explicit finite witness beating $R_{\mathrm{Ocean}}^d$ (`113, 1198, 12722, 135101` at $d=4,6,8,10$) whose Cartesian product raises the corridor directly.
  - *Structural / obstruction branch:* Proving the exact Perfect-Graph Collapse ceiling on Plotkin-shears over perfect bases (`U_1 \sqcup U_2` König collapse) and isolating the chromatic, $L_\infty$-box, and void-fraction decay bottlenecks leaves the certified corridor unchanged (`3.258858884021 < Theta(C_7) <= 3.3176672073940954`) and isolates the exact necessary conditions for any multi-scale shear tower to escape Ocean.

### 0.3 Cross-Family `agy` Council Synthesis
- **Tool Execution Log (Separate From Mathematical Evidence):**
  - Round 1 (`gemini-4-neon-medium` $\times$ `claude-opus-5-5-medium`, `--print-timeout 240s` in isolated `mktemp -d` dirs, cleaned immediately): `gemini-4-neon-medium` completed (`EXIT=0`); `claude-opus-5-5-medium` hit `print_timeout` (`EXIT=3`).
  - Round 2 (`claude-opus-5-5-low`, `--print-timeout 240s` in isolated `mktemp -d`, cleaned immediately): completed (`EXIT=0`, 48s).
- **Constructive Catches & Repairs Adopted:**
  1. *Perfect-Graph Collapse Strengthening (Gemini + Opus):* Upgraded 2-level König collapse (`U_1 \sqcup U_2`) to **all perfect conflict graphs $G[U]$** via $\mathrm{QSTAB}(G[U])$ clique-polytope integrality (`|P| <= alpha_{d_0} * alpha*(G[U])`), clarified strong-product ($\boxtimes$) vs. Cartesian-product ($\square$) hypotheses, and restricted the torus statement to finite $U \subset \mathbb{T}_{3.5}^{d_0}$.
  2. *Cayley $(C_7, \overline{C_7})$ Gluing Audit (Opus catch + exact verification):* Opus flagged that the diagonal $\{(a,a)\} \subset C_7 \boxtimes \overline{C_7}$ gives only the trivial rate $\alpha_{d_0}^{1/d_0}$ unless $\alpha(C_7^{\boxtimes (d_0+1)} \boxtimes \overline{C_7}) > 7\alpha_{d_0}$; exact computation proved $\alpha(C_7^{\boxtimes 2} \boxtimes \overline{C_7}) = 21 = 7 \cdot 3$ and $C_7^{\boxtimes 3} \boxtimes \overline{C_7}$ plateaus at $70 = 7 \cdot 10$ (`0` gain).
  3. *Continuous Torus $M$-Torsion & Snapping (Gemini + Opus):* Proved Universal Snapping $\pi_\delta(x)_i = \lfloor 2(x_i+\delta_i)\rfloor \bmod 7$ caps every finite torus packing at $\alpha(C_7^{\boxtimes n})$, while $M$-torsion subgroups break $\mathbb{Z}_7^k$-order rigidity constructively — yielding an explicit cyclic **$105$-torsion subgroup $\Lambda_{105} \subset \mathbb{T}_{3.5}^4$** (`105 > 100`).

### 0.4 Claim Ledger

| ID | Rigor Label | Verified | Headline Result |
|---|---|---:|---|
| **`M113.T3.1`** | `proved (written proof, independently reviewed)` | `true` | **Exact Zero-Conflict Conditions, Universal Snapping, & Maximal-Base Keller Invariance:** Exact Plotkin-shear and multilevel Blokh–Zyablov conditions on $\mathbb{T}_{3.5}^{2d_0}$ and $C_7^{\boxtimes 2d_0}$; Universal Snapping $\pi_\delta(x)_i = \lfloor 2(x_i+\delta_i)\rfloor \bmod 7$ gives $M_{\max}(\mathbb{T}_{3.5}^n) \equiv \alpha(C_7^{\boxtimes n})$; Maximal-Base Keller Invariance proves `0` unblocked voids for any sheared $S_\phi$ of maximal $A \times A$ (and `0` gain across all $s=1..5$ symmetric drops $S \times S$ on $I_{10} \times I_{10}$). |
| **`M113.T3.2`** | `proved (written proof, independently reviewed)` | `true` | **Perfect-Graph Collapse & Three Structural Bottlenecks:** For any finite $U$ with perfect $G[U]$ — including all 2-level asymmetric unions $U_1 \sqcup U_2$ (`max LP = max int = 10` across all `48` shifted $I_{10} \sqcup (I_{10}+s)$) — $|P| \le \alpha_{d_0}^2$ unconditionally regardless of $\phi(u)$; identifies chromatic/fiber-average, $L_\infty$-box/period-2 parity, and fixed-quotient void-fraction decay (`+8.00% -> +1.84% -> +0.0475%`) bottlenecks. |
| **`M113.T3.3`** | `computer-assisted (exact arithmetic)` | `true` | **Exact $d = 4, 6, 8, 10$ Super-Multiplicative Witnesses ($> |A|^2$) & `Fraction` Torus Verification:** Verified sparse discrete and exact `Fraction` ($d_{3.5,\infty} \ge 1$ + $\pi_0$) witnesses at $d=4$ (`108, 106, 105 > 100`), $d=6$ (`1090, 1109 > 1089`), $d=8$ (`g3 x g5 = 12,119 > 11,664`), and $d=10$ (`g5 x g5 = 134,753 > 134,689`), plus zero-slack rigidity (`0/108` and `0/1109` slack-free vertices). |
| **`M113.T3.4`** | `proved (written proof, independently reviewed)` | `true` | **Recursive Rate Formulas ($L_{\mathrm{corr}} = 2^k d_0 \to \infty$) & Constructive Repairs:** Exact rate law $R_\infty = M_0^{1/d_0}\exp(\sum_{k\ge 0} \frac{\ln\gamma_k}{2^{k+1}d_0})$, verified $C_5^{\boxtimes 2}$ recursive towers (`51 -> 521` at `3.193744`; `166 -> 5517` at `3.214001`), refutation of diagonal $(C_7, \overline{C_7})$ tautology (`alpha(C_7^2 x bar(C_7)) = 21`), and cyclic $M$-torsion repairs ($\Lambda_{10}, \Lambda_{105}$). |
| **`M113.T3.5`** | `numerical` | `true` | **Empirical Landscape Diagnostics ($d=4,6,8$):** Rigid `1029`-pt $d=6$ linear Plotkin template (`400` local 5-site MILPs stay at `1029`), `C_7^3 x C_5` SA (`71`, vs Lean `73`), `C_7^4 x C_5` seeded from `230` (`230`), `C_7^3 x bar(C_7)` SA (`66` / `70`), and `25` single-drop sheared Keller trials (`100`). |

---

## 1. Exact Zero-Conflict Conditions, Universal Snapping, & Maximal-Base Keller Invariance (`M113.T3.1`)

### 1.1 Exact Plotkin-Shear & Multilevel Blokh–Zyablov Conditions on $\mathbb{T}_{3.5}^{2d_0}$ and $C_7^{\boxtimes 2d_0}$
Let $\mathbb{T}_{3.5} := \mathbb{R}/3.5\mathbb{Z}$ with cyclic metric $d_{3.5}(x, y) := \min(|x - y|_{3.5},\, 3.5 - |x - y|_{3.5})$ and $d_{3.5,\infty}(x, y) := \max_i d_{3.5}(x_i, y_i)$. A subset $P \subset \mathbb{T}_{3.5}^n$ is zero-conflict iff $d_{3.5,\infty}(x, y) \ge 1$ for all distinct $x, y \in P$.

1. **Plotkin-Shear Doubling (`(u | u + v + \phi(u))`):** Given $U \subset \mathbb{T}_{3.5}^{d_0}$, fiber sets $V(u) \subset \mathbb{T}_{3.5}^{d_0}$, and a shear map $\phi : U \to \mathbb{T}_{3.5}^{d_0}$, put $W(u) := u + V(u) + \phi(u) \pmod{3.5}$ and $\mathcal{P} := \{(u, w) : u \in U,\, w \in W(u)\} \subset \mathbb{T}_{3.5}^{2d_0}$. Then $\mathcal{P}$ is zero-conflict **if and only if**:
   - **(C1)** For every $u \in U$, $V(u)$ is zero-conflict in $\mathbb{T}_{3.5}^{d_0}$ (equivalently $W(u)$ is zero-conflict);
   - **(C2)** For every edge $u \sim u'$ in the conflict graph $G[U]$ ($0 < d_{3.5,\infty}(u, u') < 1$), $W(u) \cap W(u') = \emptyset$ and $W(u) \sqcup W(u')$ is zero-conflict in $\mathbb{T}_{3.5}^{d_0}$, i.e.,
     $$\forall v \in V(u),\; \forall v' \in V(u'), \quad d_{3.5,\infty}\!\big(u + v + \phi(u),\; u' + v' + \phi(u')\big) \ge 1.$$
   Replacing $\mathbb{T}_{3.5}^{d_0}$ by $\mathbb{Z}_7^{d_0}$ and $d_{3.5,\infty} \ge 1$ by $d_{7,\infty} \ge 2$ gives the identical equivalence on $C_7^{\boxtimes 2d_0}$.
2. **Multilevel Coset / Blokh–Zyablov (`SepFamily`):** Given a partition $U = \bigsqcup_{c \in \mathcal{L}} U_c$ and fibers $\{W_c\}_{c \in \mathcal{L}}$, $\bigsqcup_{c \in \mathcal{L}} (U_c \times W_c)$ is zero-conflict in $C_7^{\boxtimes 2d_0}$ (or $\mathbb{T}_{3.5}^{2d_0}$) if there exists a quotient graph $H$ on $\mathcal{L}$ such that $\{(c, u) : u \in U_c\} \in \mathcal{I}(H \boxtimes G)$ and $\{(c, w) : w \in W_c\} \in \mathcal{I}(\overline{H} \boxtimes G)$ (and more generally along any list of blocks $\{(i_r, j_r)\}$ separated in either factor via `sep_1(i_r, i_s) OR sep_2(j_r, j_s)`).

### 1.2 Universal Snapping & Maximal-Base Keller Invariance
> **Theorem (Universal Snapping Equivalence):** For every $n \ge 1$, every offset $\delta \in \mathbb{R}^n$, and every zero-conflict packing $P \subset \mathbb{T}_{3.5}^n$ ($d_{3.5,\infty} \ge 1$), the map $\pi_\delta : \mathbb{T}_{3.5}^n \to \mathbb{Z}_7^n$, $(\pi_\delta(x))_i := \lfloor 2(x_i + \delta_i) \rfloor \bmod 7$, injects $P$ into an independent set of $C_7^{\boxtimes n}$. Conversely $v \mapsto v/2$ embeds $C_7^{\boxtimes n} \hookrightarrow \mathbb{T}_{3.5}^n$, so $M_{\max}(\mathbb{T}_{3.5}^n) \equiv \alpha(C_7^{\boxtimes n})$.

*Proof:* If $d_{3.5}(x_i, y_i) \ge 1$, then $u = 2(x_i+\delta_i) \bmod 7$ and $v = 2(y_i+\delta_i) \bmod 7$ satisfy $d_7(u, v) \ge 2$. Writing $u = a + \alpha$, $v = b + \beta$ with $a, b \in \{0,\dots,6\}$ and $\alpha, \beta \in [0, 1)$, $|\alpha - \beta| < 1$. If $a = b$ then $d_7(u, v) < 1$; if $a - b \equiv \pm 1 \pmod 7$ then $d_7(u, v) = 1 \pm (\alpha - \beta) \in (0, 2)$, contradicting $d_7(u, v) \ge 2$. Hence $d_{C_7}(a, b) \ge 2$ on the separating coordinate $i$, proving both injectivity and non-adjacency. $\square$

> **Proposition (Maximal-Base Keller Invariance):** Let $A \in \mathcal{I}(G)$ be maximal ($N_G[A] = V(G)$) and let $W(a) \in \mathcal{I}(G)$ be *any* maximal independent set for each $a \in A$ (in particular $W(a) = A + \phi(a)$ for *any* nonlinear shear $\phi$). Then $S_\phi := \{(a, w) : a \in A, w \in W(a)\}$ is maximal in $G \boxtimes G$ (`0` uncovered voids). On $\mathbb{T}_{3.5}^{d_0}$, $A/2$ has covering radius $\le 3/4 < 1$, so $S_\phi/2$ likewise leaves `0` voids.

*Proof:* Given any $(x, y) \in V(G) \times V(G)$, maximality of $A$ yields $a \in A \cap N_G[x]$, and maximality of $W(a)$ yields $w \in W(a) \cap N_G[y]$; hence $(a, w) \in S_\phi \cap N_{G \boxtimes G}[(x, y)]$. Verified computationally on $I_{10}, I_{33}, I_{108}$, and quadratically sheared $S_\phi(I_{10} \times I_{10})$ (`0/2401` voids); moreover, all symmetric $s=1..5$ rectangular drops $S \times S$ on $I_{10} \times I_{10}$ satisfy $\alpha(V(I_{10}\setminus S)^{\boxtimes 2}) = s^2$ (`0` gain), and `25` deterministic single-drop sheared Keller trials plateau at `100`. $\square$

---

## 2. Perfect-Graph Collapse & Three Structural Bottlenecks (`M113.T3.2`)

> **Theorem T3.1 (Perfect-Graph Collapse — Strengthening 2-Level König Collapse):**  
> Let $U \subseteq V(C_7^{\boxtimes d_0})$ (or finite $U \subset \mathbb{T}_{3.5}^{d_0}$), and let $\mathcal{P} = \{(u, w) : u \in U, w \in W(u)\} \in \mathcal{I}(C_7^{\boxtimes 2d_0})$ be *any* Plotkin-shear / Blokh–Zyablov packing with arbitrary element-wise nonlinear shifts $\phi(u)$ and arbitrary independent fibers $W(u)$. Define $w_u := |W(u)| / \alpha_{d_0} \ge 0$. Then for every clique $K \subseteq G[U]$, pairwise adjacency in $U$ forces $\bigsqcup_{u \in K} W(u) \in \mathcal{I}(C_7^{\boxtimes d_0})$, so $\sum_{u \in K} w_u \le 1$, i.e., $w \in \mathrm{QSTAB}(G[U])$ and
> $$|\mathcal{P}| \;\le\; \alpha_{d_0} \cdot \alpha_{\mathrm{clique}}^*(G[U]) \;=\; \alpha_{d_0} \cdot \max\Bigl\{\sum_{u \in U} w_u : w \in \mathrm{QSTAB}(G[U])\Bigr\}.$$
> **Corollary (2-Level König & Perfect-Graph Collapse):** Whenever $G[U]$ is **perfect** — in particular for **all 2-level Asymmetric Blokh–Zyablov unions $U = U_1 \sqcup U_2$ ($U_1, U_2 \in \mathcal{I}$)** (bipartite, König/total unimodularity integrality) and all chordal/comparability bases even with $\chi(G[U]) \ge 3$ — $\alpha_{\mathrm{clique}}^*(G[U]) = \alpha(G[U]) \le \alpha_{d_0}$, forcing $|\mathcal{P}| \le \alpha_{d_0}^2$ unconditionally regardless of $\phi(u)$.

*Verified Exhaustively:* Across all `48` nonzero shifts $U = I_{10} \sqcup (I_{10} + s)$, $\alpha_{\mathrm{LP}}^*(G[U]) = \alpha(G[U]) = 10$ identically (`cap = 100`). To beat $\alpha_{d_0}^2$, $G[U]$ **must be imperfect** ($\alpha_{\mathrm{clique}}^*(G[U]) > \alpha(G[U])$, containing an induced odd hole $C_{2k+1}$, $k \ge 2$, or odd antihole $\overline{C_{2k+1}}$, such as $C_5$ where $\alpha = 2 < 2.5 = \alpha_{\mathrm{clique}}^*$).

### Three Structural Bottlenecks Explaining Why Plotkin/BZ Towers Stall Below Ocean
1. **Chromatic & Full-Support Fiber Bottleneck:** Full support $U = \mathbb{Z}_7^{d_0}$ forces $\chi(C_7^{\boxtimes d_0}) \ge (7/\vartheta_7)^{d_0} \approx 2.109916^{d_0}$ and caps average fiber size at $\bar{w}_{d_0} \le (\vartheta_7^2 / 7)^{d_0} \approx 1.572417^{d_0}$ (`2.4725, 3.8878, 6.1132, 9.6125` for $d_0=2..5$), strictly tighter than the $K_{2^{d_0}}$-cube cap $(\vartheta_7/2)^{d_0}$ (`2.7517, 4.5647, 7.5720, 12.5607`).
2. **$L_\infty$-Box Non-Additivity & Period-2 Parity Saturation:** In $L_\infty$ ($\boxtimes$), distances take $\max$ rather than $\ell_1$-sum: any conflict in the first $d_0$-block forces `100%` separation ($\bigsqcup W(u) \in \mathcal{I}$) in the second block, defeating additive Plotkin distance amplification; meanwhile period-2 Keller shifts on $\{0,1,2\}^n$ leave `0` cavities (`Thm T36-2.4`).
3. **Fixed-Quotient Void-Fraction Decay & 1D-Interface Dilution:** Because $I_{367}$ ($3.25781$) already sits within `0.032%` of Ocean (`3.25886`) and 7-level `SepFamily` couplings only coordinate a 1D $\mathbb{Z}_7$-quotient across two $d_0$-blocks, the relative gain $\gamma_0 - 1 = \Delta_0 / M_0^2$ decays steeply:
   - $d=4$ (`I_108`): `+8.00%` (`+8/100`)
   - $d=6$ (`d6_1109`): `+1.8365%` (`+20/1089`); `g3 x g3`: `+0.0918%` (`+1/1089`)
   - $d=10$ (`g5 x g5`): **`+0.0475%`** (`+64/134689`).

---

## 3. Concrete $d = 4, 6, 8, 10$ Super-Multiplicative Witnesses & `Fraction` Torus Verification (`M113.T3.3`)

Every witness below is verified conflict-free in single-threaded sparse Python (`check_track3_plotkin_bz_shear.py`) and lifted to exact `Fraction` coordinates on $\mathbb{T}_{3.5}^{2d_0}$ ($d_{3.5,\infty} \ge 1$) with verified $\pi_0(x) = \lfloor 2x \rfloor \bmod 7$ integer floor rounding:

| Dim | Base $|A|^2$ | Ocean Target | Verified Witnesses ($> |A|^2$) | Exact Mechanism / Structure | Continuous Torus `Fraction` Audit |
|---:|---:|---:|---|---|---|
| **$4$** ($2+2$) | `100` | `113` | **`I_108 = 108`** (`+8.00%`); **`C_7^2 x C_5` glued `= 106`**; **$\Lambda_{105} = 105$** | `I_108` under `(0,3)\|(1,2)`: `39` size-2 + `10` size-3 fibers (`U_2` is a `10`-pt optimal IS in $C_7^2$); `98`-pt linear Plotkin (`49*2`); cyclic $105$-torsion `g=[18,95,64,75]` | Exact `Fraction` $d_{3.5,\infty} \ge 1$ for $\Lambda_{105}$ (`den=210`) & `I_108 + 1/8`; **`0/108` slack-free vertices** |
| **$6$** ($3+3$) | `1,089` | `1,198` | **`g3 x g3 = 1,090`**; **`d6_1109 = 1,109`** (`+1.84%`) | `1029`-pt linear Plotkin (`343*3`); 7-level `SepFamily` `g3 x g3` (`[B:31,N:29,A:1,D:2,O:2,H:2,V:2]`); `d6_1109` (`{1:59, 2:15, 3:157, 4:27, 5:71, 6:12, 7:2}`) | Exact scaled-denominator `Fraction` $d_{3.5,\infty} \ge 1$ on `d6_1109 + 1/8`; **`0/1109` slack-free vertices** |
| **$8$** ($3+5$) | `11,664` ($108^2$) | `12,722` | **`g3 x g5 = 12,119`** (`> 11,664` & `> 33*367 = 12,111`) | Asymmetric 7-level `SepFamily` blockUnion `[(B,B),(N,V),(A,V),(D,H),(H,A),(V,N),(V,D)]`; `I_108` has only `4` outside deg-1 vertices (`C_7^4 x C_5` local search stalls at `230`) | Exact factorized block-level `Fraction` $d_{3.5,\infty} \ge 1$ on all `g3`, `g5` sets & `sep7` pairs + $\pi_0$ rounding |
| **$10$** ($5+5$) | `134,689` | `135,101` | **`g5 x g5 = 134,753`** (`+64` = `+0.0475%`) | 7-level `SepFamily` `g5 x g5` (`128881 + 2*2576 + 2*152 + 2*208 = 134,753`) | Exact factorized block-level `Fraction` $d_{3.5,\infty} \ge 1$ on all `g5` sets & `sep7` pairs + $\pi_0$ rounding |

*(Note on Zero-Slack Torus Rigidity: Exhaustive pairwise check of `I_108` and `d6_1109` confirms `0/108` and `0/1109` vertices possess even a single coordinate free of a sole-separating $d_7 = 2$ contact, proving margin-preserving cell-interior shifts cannot alter combinatorial equivalence, whereas cyclic $M$-torsion subgroups like $\Lambda_{105}$ cross cell walls natively.)*

---

## 4. Exact Recursive Rate Formulas ($L_{\mathrm{corr}} = 2^k d_0 \to \infty$) & Constructive Repairs (`M113.T3.4`, `M113.T3.5`)

1. **Exact Doubling Rate Formula:** For $d_k = 2^k d_0$ and $M_{k+1} = \gamma_k M_k^2$, telescoping yields
   $$\log R_\infty \;=\; \frac{\log M_0}{d_0} + \sum_{k=0}^\infty \frac{\log \gamma_k}{2^{k+1} d_0}.$$
   Constant $\gamma_k = \gamma_* > 1$ yields finite $R_\infty = (\gamma_* M_0)^{1/d_0}$, needing $\gamma_* > 1.062016$ ($d_0=2$), $1.048776$ ($d_0=3$), $1.044332$ ($d_0=4$), or **$1.001525$** (`+206` at $d=10$, half the single-shot gap) at $d_0=5$ to beat Ocean `3.258858884021`.
2. **Verified Recursive $H = C_5^{\boxtimes 2}$ Blokh–Zyablov Towers ($L_{\mathrm{corr}}(2^k d_0) = 2^k d_0 \to \infty$):**
   Gluing along the second $C_5$ factor via $\phi(h) = 2h \bmod 5$ keeps $C_5^{\boxtimes 2}$ invariant with $M_{k+1} \ge M_k^2 / 5$ and scale-by-scale global coupling across both $2^{k-1}d_0$ halves:
   - $d_0 = 2$: `51 -> 521` in $C_7^{\boxtimes 4} \boxtimes C_5^{\boxtimes 2}$ (`max_fiber = 82`), asymptotic rate $(51/5)^{1/2} = 3.193744$;
   - $d_0 = 3$: `166 -> 5,517` in $C_7^{\boxtimes 6} \boxtimes C_5^{\boxtimes 2}$, asymptotic rate $(166/5)^{1/3} = 3.214001$.
3. **Cayley $(C_7, \overline{C_7})$ Gluing Audit (Refuting Naive Diagonal Tautology):**
   While Abelian Cayley gluing $(H, \overline{H}) = (C_7, \overline{C_7})$ ($K=7$) has $\vartheta(C_7)\vartheta(\overline{C_7}) = 7$ and preserves independence under $(x,a,b) \bowtie (y, b+s, c)$, the diagonal $\{(a,a)\} \subset C_7 \boxtimes \overline{C_7}$ achieves only the tautological rate $\alpha_{d_0}^{1/d_0}$; beating it requires $\alpha(C_7^{\boxtimes (d_0+1)} \boxtimes \overline{C_7}) > 7\alpha_{d_0}$, whereas exact MILP proves $\alpha(C_7^{\boxtimes 2} \boxtimes \overline{C_7}) = 21 = 7 \cdot 3$ and SA on $C_7^{\boxtimes 3} \boxtimes \overline{C_7}$ reaches `66` (seeded `70 = 7 * 10`).
4. **Constructive Escape Requirements:** To push recursive doubling above `3.258858884021` ($d=10 \ge 135{,}101$ or recursive $\gamma_* > 1.001525$ at $d_0=5$), a tower must combine (i) an **imperfect** base graph $G[U_k]$ ($\alpha_{\mathrm{clique}}^* > \alpha$), (ii) **rank-$\ge 2$ coupling** (e.g., $\mathbb{Z}_7^2$ 49-level `SepFamily` or superlattice torsion) to avoid 1D-interface dilution, and (iii) **wall-crossing continuous homotopy** or **non-rectangular sheared swaps** breaking the `0`-slack discrete rigidity verified above.

---

## 5. Reproduction

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  python3 -B -W error research/08_open_exploration/2026-12-31_move113-bianchi-membranes-directsum-sl-plotkin/checks/check_track3_plotkin_bz_shear.py
```

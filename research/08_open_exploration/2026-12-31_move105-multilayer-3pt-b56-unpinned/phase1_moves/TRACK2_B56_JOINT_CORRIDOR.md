# Track 2 (`S4`): `B56` Joint Linear-Log Corridor ($b, s = \Theta(\log N)$) & $\mathbb{F}_q$ Generalization

**Campaign:** Move 105 (`2026-12-31_move105-multilayer-3pt-b56-unpinned`) · **Milestone:** 2 · **Seam:** `S4` (True Asymptotic Equality, $\Theta(C_7) = \vartheta(C_7)$)  
**Source Baseline:** `3d27182121c4b838384934e19035cb832f4fb68a` (`origin/main`)  
**Builds on:** [`EXTRACTION.md`](../../2026-12-27_move98-quotient-fibers/EXTRACTION.md), [`BOUNDARIES.md`](../../2026-12-27_move98-quotient-fibers/BOUNDARIES.md), [`G03-REVIEW.md`](../../2026-12-27_move98-quotient-fibers/G03-REVIEW.md), [`HELPER_COST.md`](../../2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/HELPER_COST.md), [`TRACK3_B56_EXTRACTION_QUOTIENTS.md`](../../2026-12-31_move104-continuous-trackm-posterior-extraction/phase1_moves/TRACK3_B56_EXTRACTION_QUOTIENTS.md)  
**Standalone Verifier:** [`checks/check_track2_b56_corridor.py`](../checks/check_track2_b56_corridor.py) · **Curated Witnesses:** [`data/track2_b56_witnesses.json`](../data/track2_b56_witnesses.json)

---

## 1. Prior-Art Audit, Broken Assumptions & Implication Challenge (`AGENTS.md` Rule 2)

### 1.1 Dual Prior-Art Lookup & Broken Closed Assumptions
- **Queried:** `scripts/atlas_query.py --open-seams`, `scripts/atlas_query.py --search "B56 biclique alternating matrix VC Zarankiewicz"`, and `scripts/archive_search.py "B56 biclique rank alternating matrix"`.
- **Prior-Art Hits:** `M104 TRACK3_B56_EXTRACTION_QUOTIENTS.md` (Theorems 2.1–2.2, Corollary 2.3 closing $b=o(s), s=o(b), b+s=\omega(\log N)$), `M98 EXTRACTION.md` ($7^a$-multiplicity rank bound), `M98 G03-REVIEW.md` & `BOUNDARIES.md`, `M100 HELPER_COST.md`.
- **Broken Closed Assumptions:** Moves directly inside the **sole surviving `B56` corridor** ($b(G) = \Theta(\log N)$ AND $s(G) = \Theta(\log N)$ simultaneously) across **both** $\mathbb{F}_7$ and general odd prime-power fields $\mathbb{F}_q$ (notably $\mathbb{F}_{49} = \mathbb{F}_7[i]$), dropping M104's boundary-regime restrictions, testing nonlinear projective embeddings $u : V \to \mathbb{P}(\mathbb{F}_7^{2k})$ beyond skew-symmetric linear $M_{xy} = x^T B y$, and isolating the exact combinatorial and algebraic barriers that separate $b, s = \Theta(\log N)$ from every closed regime.

### 1.2 Implication Challenge
- **Quantifiers & Rates:** `B56` over $\mathbb{F}_q$ asks whether $\forall \epsilon > 0\,\exists C_\epsilon,\, \log(N/\alpha(G)) \le \epsilon(b(G) + s_{\mathbb{F}_q}(G)) + C_\epsilon$ uniformly over all finite simple graphs $G = (V, E)$.
- **Impact of Outcomes (strictly one-way for `S4`):**
  - *If proved over $\mathbb{F}_7$:* Forces $L_1(n) = e^{o(n)}$ for all 1-parity supports $S_n \subseteq Q_H^n$ (Theorem 2.5 below).
  - *If proved over $\mathbb{F}_{49}$:* Forces **both** $L_1(n) = e^{o(n)}$ and (per Track 3's `L_2(n) <-> B56_{F_49}` equivalence) $L_2(n) = e^{o(n)}$, collapsing pinned-$h$ two-check quotients via M104 Theorem 3.1 ($\chi_f \le L_1 L_2$) and tightening unpinned two-check quotients via `LOCAL_CHECKS.md` Control 3 ($\chi_f \le L_1^8 L_2$).
  - *If refuted:* Constructs $G_n$ with $b(G_n), s(G_n) = O(\log N_n)$ and $\alpha(G_n) \le N_n^{1-\epsilon}$ ($\epsilon > 0$). By `EXTRACTION.md`'s generic $b + 54s$ encoding ($|V|^{1/m} \le 2 < t := \vartheta(C_7)^3/7 \approx 5.2167554$), a counterexample impacts $\Theta(C_7)$ only if it embeds natively in $Q_H^n$ at rate $t$.

---

## 2. Proof Side (2a): Tightened Structure, Boundary Narrowing & Barrier Audit over $\mathbb{F}_q$

Throughout this section, let $q = p^r$ be any odd prime power ($p \neq 2$, in particular $q = 7$ and $q = 49 = 7^2$), let $G = (V, E)$ be a finite simple graph on $N = |V| \ge 1$ vertices, let $b = b(G)$ be the non-edge biclique cover number of $\overline{G}$, and let $s_q = s_{\mathbb{F}_q}(G) = 2k$ be the least $\mathbb{F}_q$-rank of an alternating matrix $M \in \mathbb{F}_q^{V \times V}$ nonzero on every edge of $G$.

### 2.1 Generalized $\mathbb{F}_q$ Bounds & Subcube-Helly Normal Form (`proved (written proof)`)

**Theorem 2.1 ($\mathbb{F}_q$ Symplectic-Spread Bound, Exact $s_q \le 2$ Characterization, and $\mathbb{F}_{49}/\mathbb{F}_7$ Comparison).**
1. *(General $\mathbb{F}_q$ clique cap, weight bound, and boundary closure):* Over any odd prime-power field $\mathbb{F}_q$, any alternating matrix $M$ of rank $s_q = 2k$ factors as $M_{xy} = \omega_q(u(x), u(y))$ for $u : V \to \mathbb{F}_q^{2k}$. The matrix $P_{xy} = 1 - M_{xy}^{q-1} \in \mathbb{F}_q^{V \times V}$ satisfies $P_{xx} = 1$, $P_{xy} = 0$ on $E(G)$, and
   $$\omega(G) \le \mathrm{rank}_{\mathbb{F}_q}(P) \le 1 + \binom{s_q + q - 2}{q - 1} \le 1 + s_q^{q-1}.$$
   Applying the $q^k + 1$ Lagrangian $k$-subspaces of $\mathbb{F}_{q^k} \times \mathbb{F}_{q^k}$ (with trace form $\mathrm{Tr}_{\mathbb{F}_{q^k}/\mathbb{F}_q}(x_1 y_2 - y_1 x_2)$) gives
   $$\chi(G) \le q^{s_q/2} + 1, \qquad \alpha(G) \ge \frac{N}{q^{s_q/2} + 1}, \qquad \text{and} \qquad \sum_{x \in V} 2^{-w(t(x))} \le 1 + s_q^{q-1} \implies N \le 2^b(1 + s_q^{q-1}).$$
   Hence M104 Corollary 2.3 extends verbatim to $\mathbb{F}_q$: $\log(N/\alpha(G)) = o(b + s_q)$ holds unconditionally whenever $b = o(s_q)$, $s_q = o(b)$, or $b + s_q = \omega(\log N)$, isolating $b = \Theta(\log N)$ AND $s_q = \Theta(\log N)$ as the sole open regime for every odd $q$.
2. *(Exact $s_q \le 2$ characterization):* For every nonempty graph $G$ and odd prime power $q$,
   $$s_{\mathbb{F}_q}(G) \le 2 \iff \chi(G) \le q + 1.$$
   (This sharpens M104 Theorem 2.2's $s=2 \implies \chi \le 9$ note to exact $\chi \le 8$ over $\mathbb{F}_7$, and gives $\chi \le 50$ over $\mathbb{F}_{49}$.) *Proof:* ($\Rightarrow$) For $k = 1$, $\mathbb{F}_q^2$ is covered by $q + 1$ lines $W_a = \{(x, ax)\}$ ($a \in \mathbb{F}_q$) and $W_\infty = \{(0, y)\}$. Any vertex with $u(x) = 0$ has $M_{xy} = 0$ for all $y$, hence is isolated in $G$ and may be placed in $W_\infty$ without conflict, yielding a proper $(q+1)$-coloring. ($\Leftarrow$) Given a proper $(q+1)$-coloring, map the color classes to nonzero representatives of the $q+1$ distinct lines in $\mathbb{F}_q^2$; distinct lines have nonzero determinant. $\square$
3. *(Field monotonicity $\mathbb{F}_{49}$ vs $\mathbb{F}_7$):* Since $\mathbb{F}_7 \hookrightarrow \mathbb{F}_{49}$, every $\mathbb{F}_7$-alternating matrix is $\mathbb{F}_{49}$-alternating of identical rank, so $s_{\mathbb{F}_{49}}(G) \le s_{\mathbb{F}_7}(G)$. Conversely, writing an $\mathbb{F}_{49}$-alternating matrix $M = A + i B$ over $\mathbb{F}_{49} = \mathbb{F}_7[i]$ ($i^2 = -1$) gives two $\mathbb{F}_7$-alternating matrices $A, B$ of $\mathbb{F}_7$-rank $\le 2 s_{\mathbb{F}_{49}}(G)$ whose simultaneous vanishing is required for $M_{xy} = 0$ (matching 2-check parity in $Q_H^n$). Thus `B56` over $\mathbb{F}_{49}$ implies `B56` over $\mathbb{F}_7$, while any $\mathbb{F}_7$-counterexample is automatically an $\mathbb{F}_{49}$-counterexample.

**Theorem 2.2 (Subcube-Helly Normal Form, Bilinear Multiplicity & Sign-Rank).**
1. *(Clique-fiber reduction):* In the corridor $b, s_q = \Theta(\log N)$, each fiber $t^{-1}(z)$ ($z \in \{-1, 0, +1\}^b$) is a clique of $G$ of size $\le 1 + s_q^{q-1} = O((\log N)^{q-1})$. Choosing one representative per nonempty fiber gives $V_0 \subseteq \{-1, 0, +1\}^b$ with $|V_0| \ge N / (1 + s_q^{q-1})$ and $G[V_0] \cong P_3^{\boxtimes b}[V_0]$, incurring only $O(\log\log N) = o(b + s_q)$ loss in $\log(N/\alpha)$.
2. *(Subcube-Helly geometry):* Associate to each $x \in V_0$ the subcube $H(x) := \{\sigma \in \{-1, +1\}^b : \forall c \in [b],\, x_c \neq 0 \implies \sigma_c = x_c\}$ of cardinality $2^{b - w(x)}$. Then:
   - $\{x, y\} \in E(G[V_0]) \iff x \neq y \land H(x) \cap H(y) \neq \emptyset$ (subcube intersection graph);
   - An independent set in $G[V_0]$ is a collection of pairwise disjoint subcubes in $\{-1, +1\}^b$;
   - By Helly's property for subcubes, every clique corresponds to a point $\sigma \in \bigcap_{x \in K} H(x)$, so pointwise cover multiplicity across $\{-1, +1\}^b$ is at most $1 + s_q^{q-1}$ everywhere.
3. *(Exact bilinear non-edge multiplicity & sign-rank):* For all $x, y \in V$, the biclique separation count $m(x, y) := |\{c \in [b] : t(x)_c t(y)_c = -1\}|$ satisfies
   $$m(x, y) = \frac{1}{2} \sum_{c=1}^b \big(t(x)_c^2 t(y)_c^2 - t(x)_c t(y)_c\big),$$
   which has integer rank $\le 2b$ over $\mathbb{Q}$ (and $\mathbb{F}_q$). Since $m(x, y) = 0$ on $E(G) \cup \Delta$ and $m(x, y) \ge 1$ on $E(\overline{G})$, $m(x, y) - \frac{1}{2}$ is $-1/2 < 0$ on $E(G) \cup \Delta$ and $\ge 1/2 > 0$ on $E(\overline{G})$, giving $\mathrm{sign\text{-}rank}(A_{\overline{G}} - A_G - I) \le 2b + 1 = O(\log N)$ (off-diagonal $\mathrm{sign\text{-}rank} \le 2b + 1$) and nondeterministic communication complexity $\le \lceil \log_2(2b) \rceil = O(\log\log N)$ for $\overline{G}$.

### 2.2 Narrowing the Joint Corridor & Symplectic Subspace Conservation (`proved (written proof)`)

**Theorem 2.3 (Near-Minimum Biclique Rigidity at $b = \log_2 N + o(\log N)$).**
*Let $G$ have $N$ vertices, $b = (1 + \delta)\log_2 N$ ($\delta \ge 0$), and $s_q = N^{o(1)}$ (in particular $s_q = O(\log N)$). Set $p := \frac{\delta}{1+\delta}$ (for $\delta > 0$). Then:*
$$\log_2 \frac{N}{\alpha(G)} \le b\big(p \log_2 3 + H_2(p)\big) + O\big(\log(1 + s_q^{q-1})\log b + \log b\big),$$
*(equivalently $+ O_\delta(\log(1+s_q^{q-1}) + \log b)$ for any fixed $\delta \in (0, 1]$; for $\delta > 1$, $p > 1/2$ and $b > 2\log_2 N$ make $p\log_2 3 + H_2(p) > 1$ and the inequality holds trivially since $\log_2(N/\alpha(G)) \le \log_2 N < b/2$). In particular, if $b = \log_2 N + o(\log N)$ and $s_q = N^{o(1)}$, then $\alpha(G) = N^{1 - o(1)}$ unconditionally. Hence any `B56` counterexample achieving $\alpha(G) \le N^{1-\epsilon}$ ($\epsilon > 0$) must satisfy **both** $s_q \ge 2\epsilon \log_q N$ **and** $b \ge (1 + \delta(\epsilon))\log_2 N$, where $\delta(\epsilon) > 0$ is the unique positive root of $\delta\log_2 3 + (1+\delta)\log_2(1+\delta) - \delta\log_2\delta = \epsilon$ (independent of $q$; e.g., $\epsilon = 1/2$ gives $\delta(1/2) \approx 0.0729235$, forcing $b \ge 1.07292 \log_2 N$).*

*Proof.* For $\delta > 1$, $\log_2(N/\alpha(G)) \le \log_2 N < b/2 < b(p\log_2 3 + H_2(p))$ directly. Assume $\delta \in [0, 1]$. Reduce to $V_0 \subseteq \{-1, 0, +1\}^b$ with $N_0 = |V_0| \ge N / (1 + s_q^{q-1})$. Put $r(x) := b - w(x)$ (number of zero coordinates). Theorem 2.1's weight bound $\sum_{x \in V_0} 2^{-w(x)} \le 1 + s_q^{q-1}$ reads $\sum_{x \in V_0} 2^{r(x)} \le 2^b (1 + s_q^{q-1})$. Set $r_0 := \lceil b - \log_2 N_0 + \log_2(1 + s_q^{q-1}) \rceil \le \delta \log_2 N + 2\log_2(1+s_q^{q-1}) + 1$. By Markov's inequality, at least $N_0 / 2$ vertices of $V_0$ lie in $V_{\le r_0} := \{x \in V_0 : r(x) \le r_0\}$. Any neighbor $y \in V_{\le r_0}$ of $x \in V_{\le r_0}$ in $P_3^{\boxtimes b}$ may choose any of $3^{r(x)}$ symbols on $x$'s zero positions and must match $x_c$ or place $0$ on the remaining $b - r(x)$ positions, placing $0$ in at most $r_0$ positions overall; hence
$$\Delta\big(G[V_{\le r_0}]\big) \le 3^{r_0} \sum_{j=0}^{r_0} \binom{b}{j} = 2^{b\big((r_0/b)\log_2 3 + H_2(r_0/b)\big) + O(\log b)}$$
for $r_0 \le b/2$ (and if $r_0 > b/2$ then $\log_2(1+s_q^{q-1}) = \Omega((1-\delta)b)$ or $p \to 1/2$). Since $\frac{r_0}{b} \le p + \eta$ with $\eta = O(\frac{\log(1+s_q^{q-1})}{b})$ and $|H_2(p+\eta) - H_2(p)| \le \eta \log_2(b) + O(\eta)$ (or $O_\delta(\eta)$ for fixed $\delta > 0$), greedy independent-set extraction $\alpha(G) \ge |V_{\le r_0}| / (1 + \Delta(G[V_{\le r_0}]))$ yields the claimed bound (and $\alpha(G) = N^{1 - o(1)}$ whenever $\delta = o(1)$). $\square$

**Proposition 2.4 (Symplectic Subspace Conservation Law).**
*For any linear subspace $W \subseteq \mathbb{F}_q^{2k}$, $\mathrm{rank}(\omega_q|_W) = \dim W - \dim(W \cap W^\perp) \ge 2\dim W - 2k$, so*
$$\mathrm{codim}(W) + \frac{1}{2}\mathrm{rank}(\omega_q|_W) \ge k.$$
*Hence restricting $u : V \to \mathbb{F}_q^{2k}$ to $u^{-1}(W)$ and applying Theorem 2.1's Lagrangian coloring inside $W$ can never exceed $\Theta(N / q^k)$ (matching full Lagrangian projection at $\dim W = k$, $\mathrm{rank}=0$).*

### 2.3 Exact Hereditary Bridge (`B56 => L_1(n) = e^{o(n)}` and `L_2(n) = e^{o(n)}`) (`proved (written proof)`)

**Theorem 2.5 (Monotonicity & Greedy Telescoping Bridge).**
1. *($\mathbb{F}_7$ / $L_1(n)$ bridge):* For every nonempty 1-parity support $S_n \subseteq Q_H^n$ and every nonempty subset $U \subseteq S_n$, both $b$ and $s_{\mathbb{F}_7}$ are monotone under induced subgraphs: $b(G_Q[U]) \le b(G_Q[S_n]) \le 539n$ and $s_{\mathbb{F}_7}(G_Q[U]) \le s_{\mathbb{F}_7}(G_Q[S_n]) \le 49n$. By the greedy independent-set telescoping identity $\phi(m) = \sum_{j=1}^m \lceil j / R \rceil^{-1}$ (where $R := \max_{\emptyset \neq U \subseteq S_n} |U|/\alpha(G_Q[U])$ and removing $\ge \lceil m/R \rceil$ vertices drops $\phi$ by $\ge 1$),
   $$\chi_f(G_Q[S_n]) \le \chi(G_Q[S_n]) \le (1 + \ln |S_n|) \max_{\emptyset \neq U \subseteq S_n} \frac{|U|}{\alpha(G_Q[U])}.$$
   If `B56` holds over $\mathbb{F}_7$, then for every $\epsilon > 0$, $\chi_f(G_Q[S_n]) \le (1 + n\ln 49) e^{588\epsilon n + C_\epsilon}$, proving $L_1(n) = e^{o(n)}$.
2. *($\mathbb{F}_{49}$ / $L_2(n)$ bridge):* Combining this exact telescoping inequality with Track 3's reduction of $L_2(n)$ supports to $b(G_Q[U]) = O(n)$ and $s_{\mathbb{F}_{49}}(G_Q[U]) = O(n)$, `B56` over $\mathbb{F}_{49}$ likewise proves $L_2(n) = e^{o(n)}$ (and thus collapses pinned-$h$ two-check quotients via M104 Theorem 3.1).

### 2.4 Why Six Standard Proof Routes Break in the Interior of $b, s = \Theta(\log N)$

| Proof Candidate | Exact Contribution | Precise Barrier in $b, s = \Theta(\log N)$ |
|---|---|---|
| **Pure $b$, $\omega \le 1+s^6$, $m(x,y)$** | Forces $G = P_3^{\boxtimes b}[V_0]$ with $\sum 2^{-w(x)} \le 1+s^6$. | **Refuted by thinned $C_5^{\boxtimes m}[S]$ (`G03-REVIEW.md`):** $b \le 3m = O(\log N)$, $\omega \le 24$, $m(x,y) = \Omega(b)$ on $\Omega(N^2)$ pairs, yet $\alpha \le N^{25/26}$. Any proof must use $M_{xy} = \omega(u(x), u(y))$ essentially. |
| **$7^a$-multiplicity rank bound (`EXTRACTION.md`)** | Every $U$ of size $> (1+s^6)\sum_{j < 7^a}\binom{b}{j}2^j$ has a pair $M_{xy}=0$ with $7^a \mid m(x,y) > 0$. | Bounds $\alpha(H_{7^a}) \le N^\epsilon$ for a subgraph $H_{7^a} \subseteq \overline{G}$ (a clique/pair-existence statement in $\overline{G}$), which does not control $\omega(\overline{G}) = \alpha(G)$ without extra symmetry/structure. |
| **Biclique VC-dimension** | $\mathrm{VC}_{\text{closed}}(P_3^{\boxtimes b}) \le \lfloor b\log_2 3 \rfloor$ (verified $= b$ for $b=1,2,3$); $C_5^{\boxtimes m}[S]$ also has $\mathrm{VC} = O(\log N)$. | VC-dim $= \Theta(\log N)$ makes Haussler packing & semi-algebraic Ramsey/Zarankiewicz exponents $N^{1/\mathrm{VC}} = \Theta(1)$ vacuous. |
| **Zarankiewicz / $K_{t,t}$-freeness** | Works only if $G$ forbids $K_{t,t}$ for small $t$. | False even for `B56` graphs ($K_{N/2, N/2}$ has $b = O(\log N), s = 2$, and contains $K_{N/2,N/2}$). |
| **Hypergraph containers** | Bounds the *count* of independent sets $i(G)$ via small fingerprints. | Does not lower-bound $\alpha(G)$ when $\omega(G) \le 1 + s^6$; $\overline{G}$ is dense ($1 - O((\log N)^{-6})$), opposite to sparse-container hypotheses. |
| **Recursive bisection on $\{-1,0,+1\}^b$** | Splits $V = A_i \sqcup B_i \sqcup Z_i$ with no $A_i$–$B_i$ edges. | When $b = (1+\delta)\log_2 N$ ($\delta > 0$), vertices can have $w(x) = b/(1+\delta)$, giving $|Z_i| \ge \frac{\delta}{1+\delta}N$ on every coordinate; duplicating $Z_i$ blows up by $(1 + |Z_i|/N)^b > N$ while dropping $Z_i$ shrinks by $(1 - |Z_i|/N)^b \ll N$. |

---

## 3. Counterexample Side (2b): Algebraic Obstructions & `wick` CPU Optimization

### 3.1 Universal Expander Obstruction & Algebraic Family Audit (`proved` + `computer-assisted (exact arithmetic)`)

**Theorem 3.1 (General Spectral-Expander Exclusion).** *Let $G$ be a $d$-regular graph on $N$ vertices with normalized second eigenvalue $\eta = \max_{v \perp \mathbf{1}} |\langle v, A v \rangle| / (d \|v\|_2^2) > 0$. Then $b(G) \ge \frac{N - 1 - d}{2N\eta^2}$. In particular, any regular family with $\omega(G) \le 1 + s^6$ ($s = O(\log N)$, forcing $N - 1 - d = \Omega(N/s^6)$) and $\eta = o((\log N)^{-3.5})$ (or $\eta = o(1/\sqrt{\log N})$ when $d \le (1-c)N$) violates $b(G) = O(\log N)$.*

Verified on finite controls in [`checks/check_track2_b56_corridor.py`](../checks/check_track2_b56_corridor.py):

| Algebraic Family | Finite Witness Tested | Exact $(N, \alpha, \chi_f)$ | Exact $(b, s)$ Failure Mechanism |
|---|---|---|---|
| **`PG(2,7)` Polarity $ER_7$** | $N = 57$ (49 deg-8 + 8 deg-7 isotropic vertices; `check_track2_b56_corridor.py`) | $\alpha = 15$, $\chi_f = 53/13 \approx 4.0769$ | $\lambda_1 \approx 7.875$, $\lambda_2 = \sqrt{7} \approx 2.646 \implies \eta = \Theta(q^{-1/2}) \implies b = \Omega(q) = \Omega(N^{1/2})$ |
| **Paley($p$)** | $p = 17, 29$ (`check_track2_b56_corridor.py`) | $p=17$: $\alpha=3, \chi_f = 17/3$; $p=29$: $\alpha=4, \chi_f = 29/4$ | $\eta = \Theta(N^{-1/2}) \implies b = \Omega(N)$ |
| **Hermitian Unital $U_H(7)$ over $\mathbb{F}_{49}$** | $N = 7^3 + 1 = 344$ (`check_track2_b56_corridor.py`) | Unital polarity / $\mathrm{Im}(H)$ rank $\le 6$ | Orthogonal design subspaces satisfy $\dim_1 + \dim_2 \le 3$ over $\mathbb{F}_{49}$, capping unital bicliques at $(q+1)^2 \implies b = \Omega(q^2)$ (or $\Omega(q)$ via expander gap) |
| **Symplectic $\mathbb{P}(\mathbb{F}_7^{2k})$ & $\{0,1\}^{2k}$** | $k=2$: $N=400$ / $N=16$ (`M104`) | $\alpha = 8$ ($k=2$ proj), $B^2 = 49I + 8J$ | $\dim A + \dim B \le 2k \implies |A||B| \le N \implies b = \Omega(N)$ |
| **Cubic-norm $\mathbb{F}_{7^3}$ & Frankl–Rödl $Y_8$** | $343v$ / $128v$ (`M104`) | $\eta = 0.1053$ / $\eta = 1/7$ | $\eta = O(1/q^{1/2})$ / $\eta = 1/(m-1)$ forces $b = \Omega(q)$ / $\Omega(m^2)$ (and $2^{\Omega(m)}$ for shifted Frankl–Rödl) |
| **Strong/Lex/Co-normal Powers $H^{\boxtimes m}$** | $Q_H^2 \langle a \rangle^2$ ($49v$, `check_track2_b56_corridor.py`) | $\alpha = 4$, $\chi_f = 12.25$, $b = 8$, exact $s = 4$ | Every base graph with $\omega(H) \ge 2$ satisfies $\omega(H^{\boxtimes m}) \ge 2^m \implies s(H^{\boxtimes m}) \ge 2^{m/6}$ (exponential in $m$) |

### 3.2 `wick` CPU Bit-Sliced C++ / CP-SAT / HiGHS Search & Native $Q_H^n$ Embedding Audit

Using zero-matmul OpenMP bit-sliced C++ (`g++ -O3 -march=native -fopenmp`, packed `uint64_t` bitmasks + popcount + `uint8_t` mod 7) on `wick`, cross-verified independently by OR-Tools CP-SAT (`wick`) and HiGHS MILP/LP (`local macOS` + `wick`):

1. **Skew-symmetric bilinear $M_{xy} = x^T B y \pmod 7$ on $\{-1, 0, +1\}^b$ (`numerical` + `computer-assisted`):**
   Across $200$ random skew-symmetric $B \in \mathbb{F}_7^{b \times b}$ and $5$ greedy orderings each, admissible subsets $V \subseteq \{-1, 0, +1\}^b$ plateaued at $|V|/\alpha \approx 5.37$–$5.74$:
   - $b=6$: best $|V|=155$, heuristic $|V|/\alpha = 5.7407$;
   - $b=7$: best $|V|=306$, heuristic $|V|/\alpha = 5.3684$;
   - $b=8$: best $|V|=630$, heuristic $|V|/\alpha = 5.5752$.
2. **Nonlinear Projective Embeddings $u : V \to \mathbb{P}(\mathbb{F}_7^4)$ ($s = 4$, `computer-assisted (exact arithmetic)`):**
   Dropping linearity in $x$ and optimizing $u : V \to \mathbb{P}(\mathbb{F}_7^4)$ ($400$ points, $\chi \le 50$ ceiling) via MRV-lookahead C++ search produced strictly verified witnesses stored in [`data/track2_b56_witnesses.json`](../data/track2_b56_witnesses.json):
   - **`w6_b6_s4` ($b \le 6$, exact $s = 4$):** $|V| = 223 > 2^6$ (`w_hist = {2: 60, 3: 121, 4: 42}`), $|E| = 10{,}549$, exact $\alpha = 14$ (CP-SAT $=$ HiGHS MILP), $|V|/\alpha = 15.9286$ ($\frac{\ln(|V|/\alpha)}{b+s} = 0.2768$), and exact $\chi_f = 33.0$ (matching $\max_\sigma |C(\sigma)| = 33$, certified by unbounded HiGHS LP + clique-MILP column generation with dual `max_w = 1.000000`; $\frac{\ln\chi_f}{b+s} = 0.3497$).
   - **`w7_b7_s4` ($b \le 7$, exact $s = 4$):** $|V| = 271 > 2^7$ (`w_hist = {3: 224, 4: 42, 5: 5}`, zero weight-$\le 2$ vertices!), $|E| = 15{,}091$, exact $\alpha = 14$ (CP-SAT $=$ HiGHS MILP), $|V|/\alpha = 19.3571$ ($\frac{\ln(|V|/\alpha)}{b+s} = 0.2694$), and exact $\chi_f = 32.0$ (matching $\max_\sigma |C(\sigma)| = 32$, certified by unbounded HiGHS LP + clique-MILP column generation with dual `max_w = 1.000000`; $\frac{\ln\chi_f}{b+s} = 0.3151$).
   - *Finite-size vs asymptotic regime:* Note that at $b \le 7, s = 4$, $1 + s^6 = 4{,}097 \gg 2^b$ (and $\omega(\mathbb{P}(\mathbb{F}_7^4)) \ge 29 > \binom{7}{3} = 35$ barely binds), so the polynomial clique cap does not yet constrain middle-weight layers; $1 + b^6 < 2^b$ only engages at $b \ge 30$, explaining why finite $b \le 7$ witnesses reach high $\chi_f$ near the $s=4$ ceiling $50$ without breaking the asymptotic $s=O(\log N)$ regime.
3. **Native $Q_H^n$ Supports & Rate-$t$ Embedding Audit ($t = \vartheta(C_7)^3/7 \approx 5.2167554$):**
   - **$Q_H^2 \langle (1,2) \rangle^2$ (`49v`, `computer-assisted (exact arithmetic)`):** $|S| = 49$ ($|S|^{1/2} = 7 > t$), exact $\alpha = 4$, exact $\chi_f = 12.25$, $b(C_7^2) = 4 \implies b \le 8$, and an explicit $\mathbb{P}(\mathbb{F}_7^4)$ embedding (`qh2_line_sq_s4_U` in `data/track2_b56_witnesses.json`) + $\chi_f = 12.25 > 8$ proves **$s((C_7^2)^{\boxtimes 2}) = 4$** exactly.
   - **$Q_H^2$ greedy/CP-SAT supports:** $c = (1,1)$ greedy gives $|S|=33, \alpha=10$ ($3.30$); $c = (1,2)$ greedy gives $|S|=81, \alpha=9$ ($9.00$).
   - **$Q_H^3 \langle (1,2) \rangle^3$ (`343v`):** Best 1-parity $c=(1,2,4)$ reaches $|S|=87 < t^3 \approx 141.97$, $\alpha=7$ ($|S|/\alpha = 12.4286$), capped by `EXTRACTION.md`'s Product Lemma ($2^{\#\text{conflicting blocks}} \le 7 \implies \le 2$ free blocks).
   - **Generic $Q_H^m$ root barrier:** Any abstract `B56` witness encoded via $m = b + 54s$ coordinates has support root $|V|^{1/m} \le 2 < \sqrt{21} < t$, and even raw $P_3^{\boxtimes b}$ has $|V|^{1/b} \le 3 < t$. Thus no abstract `(b, s)` witness found here embeds natively into $Q_H^n$ at rate $t$ (except $Q_H^2 \langle a \rangle^2$ at $n=2$, which fails to scale at $n \ge 3$ by the Product Lemma).

---

## 4. Resolution Status & Verification Summary

- **Narrowed Joint Corridor (`proved (written proof)`):** Any counterexample to `B56` over $\mathbb{F}_q$ ($q = 7, 49$) must lie in the strict interior $b \ge (1 + \delta(\epsilon))\log_2 N$ and $s_q \ge 2\epsilon \log_q N$; any $d$-regular counterexample with $\omega \le 1+s_q^{q-1}$ must have $\eta = \Omega((\log N)^{-(q-1)/2 - 1/2})$ (or $\eta = \Omega(1/\sqrt{\log N})$ when $d \le (1-c)N$, i.e. non-expander), respect the $7^a$-multiplicity rank bound and Helly overlap cap $\le 1 + s_q^{q-1}$ on subcubes in $\{-1, +1\}^b$, and evade $L_1(n) = e^{o(n)}$ (or $L_2(n) = e^{o(n)}$ over $\mathbb{F}_{49}$).
- **Open Core (`conjecture`):** Whether $\log(N/\alpha(G)) = o(b + s_q)$ holds unconditionally in the interior joint linear-log corridor $b \ge (1+\delta)\log_2 N$, $s_q = \Theta(\log N)$ remains **open** (both for $q = 7$ and $q = 49$).
- **Standalone Verification (`PASS`):** `OMP_NUM_THREADS=1 ... CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error research/08_open_exploration/2026-12-31_move105-multilayer-3pt-b56-unpinned/checks/check_track2_b56_corridor.py` verifies the full Calibration Quartet (`W32.3`, `C_5^4` KF, `G_27`, `H_8`, `P_6`), all proof-side finite/exact algebraic identities over $\mathbb{F}_7$ and $\mathbb{F}_{49}$, and all curated witnesses (`w6_b6_s4`, `w7_b7_s4`, `Q_H^2 <a>^2`, `ER_7`, `Paley(17/29)`, `U_H(7)`).

# Track 3 (`S4`): `B56` $(b(G), s(G))$ Extraction & Non-Product Coupled Two-Check Quotients

**Campaign:** Move 104 (`2026-12-31_move104-continuous-trackm-posterior-extraction`) · **Milestone:** 3 · **Seam:** `S4` (True Asymptotic Equality, $\Theta(C_7) = \vartheta(C_7)$)  
**Source Baseline:** `f5274628bb3ddc662f433bac0f0723ef9f8512e7` (`origin/main`)  
**Builds on:** [`EXTRACTION.md`](../../2026-12-27_move98-quotient-fibers/EXTRACTION.md), [`FIBERS.md`](../../2026-12-27_move98-quotient-fibers/FIBERS.md), [`G03-REVIEW.md`](../../2026-12-27_move98-quotient-fibers/G03-REVIEW.md), [`BOUNDARIES.md`](../../2026-12-27_move98-quotient-fibers/BOUNDARIES.md), [`HELPER_COST.md`](../../2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/HELPER_COST.md), [`LOCAL_CHECKS.md`](../../2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/LOCAL_CHECKS.md), [`CYCLES.md`](../../2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/CYCLES.md), [`SYSTEMATIC.md`](../../2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/SYSTEMATIC.md), [`COUNCIL.md`](../../2026-12-28_move100-cross-disciplinary-blackboard/phase3_audit/COUNCIL.md), [`S4_AND_S3_SYNTHESIS.md`](../../2026-12-31_move103-s1-s3-s4-cross-seam-push/phase1_moves/S4_AND_S3_SYNTHESIS.md)  
**Standalone Verifier:** [`checks/check_track3_b56_quotients.py`](../checks/check_track3_b56_quotients.py)

---

## 1. Prior-Art Lookup, Broken Assumptions & Implication Challenge

### 1.1 Dual Prior-Art Lookup & Broken Closed Assumptions
- **Queried:** `atlas_query.py --open-seams`, `atlas_query.py --search`, and `archive_search.py` for `"B56"`, `"b(G) s(G) extraction theorem"`, `"biclique cover alternating matrix"`, `"G03-REVIEW BOUNDARIES"`.
- **Prior-Art Hits:**
  - `S4` / `B56` (`EXTRACTION.md`, `FIBERS.md`, `G03-REVIEW.md`, `BOUNDARIES.md`, `SUPPORT.md`, `HELPER_COST.md`, `move99/QUOTIENT.md`).
  - `S4` / `LOCAL_CHECKS` (`LOCAL_CHECKS.md`, `CYCLES.md`, `SYSTEMATIC.md`, `COUNCIL.md`, `M102` `Thm B2`/`Thm B4`, `M103` `T_Delta^3` & $D(\mathbb{Z}_7)=7$ collapses).
- **Broken Closed Assumptions:**
  1. **`B56` unrestricted $(b(G), s(G))$:** Drops `EXTRACTION.md`'s subexponential trellis-width hypothesis ($W = e^{o(n)}$) and `BOUNDARIES.md`'s spectral-expander / diamond / line restrictions to attack the exact unrestricted graph reformulation on all finite simple graphs $G = (V, E)$.
  2. **Non-product coupled two-check quotients:** Drops `M102` `Thm B4`'s isolated $W_1^{n-r} \times D_u$ geometry and `M103`'s product/dense holonomy ($T_\Delta^3$, $\{0,1\}^7 \setminus \{0\}$) to analyze general pinned-$h$ component-dependent 2-dim checks $V_x = \langle h, b_D \rangle$ ($\mathcal{B}_D \ne \emptyset$ on every component $D$ of $G_h$).

### 1.2 Implication Challenge (`AGENTS.md` Rule 2)
1. **`B56` $\forall \epsilon > 0\,\exists C_\epsilon,\; \log(|V|/\alpha(G)) \le \epsilon(b(G) + s(G)) + C_\epsilon$:**
   - **Quantifiers & Costs:** By `EXTRACTION.md`'s Representation Theorem ($\max\{b(G)/539,\, s(G)/49\} \le m(G) \le b(G) + 54 s(G)$), proving `B56` certifies subexponential independence loss ($L_1(n) = e^{o(n)}$) for **every** 1-parity quotient support $S_n \subseteq Q_H^n$, turning any rate-$t$ ($t = T^3/7 \approx 5.2167554$) 1-check support into an asymptotic rate-$T$ code in $C_7^{\boxtimes 3n}$.
   - **Counterexample Implications:** Constructing a family with $b(G_n), s(G_n) = O(\log |V_n|)$ and $\alpha(G_n) \le |V_n|^{1-\epsilon}$ ($\epsilon > 0$) refutes uniform 1-parity extraction (`B56`). However, by `BOUNDARIES.md`, `EXTRACTION.md`'s generic $b + 54 s$ encoding has support root $\le 2 < \sqrt{21}$, so a counterexample requires a native rate-$t$ embedding into $Q_H^n$ to influence $\Theta(C_7)$.
2. **Non-Product Coupled Two-Check Quotients ($V_x = \langle h, b_D \rangle$):**
   - **Quantifiers & Costs:** Attaining $\sum_{x \in S_n} 7^{-r_x} = t^{n - o(n)}$ with $r_x \le 2$ (equivalently $|S_n| = t^{n - o(n)}$) yields $A_{3n} \ge 7^{n-2}|S_n| = T^{3n - o(n)}$ (`LOCAL_CHECKS.md` (1)), proving $\Theta(C_7) = \vartheta(C_7)$.
   - **One-Way Discipline:** Any impossibility or reduction theorem for $V_x = \langle h, b_D \rangle$ is strictly a **one-way `S4` closure** and never implies $\Theta(C_7) < \vartheta(C_7)$.

---

## 2. `B56` $(b(G), s(G))$ Extraction Problem (`EXTRACTION.md`)

Let $G = (V, E)$ be a finite simple graph with $N = |V| \ge 1$ vertices, $b = b(G)$ the edge-biclique cover number of $\overline{G}$ (complete bipartite subgraphs $(A_i, B_i)$ covering all nonedges of $G$, with no restriction inside $A_i$ or $B_i$), and $s = s(G)$ the minimum $\mathbb{F}_7$-rank of an alternating matrix $M \in \mathbb{F}_7^{V \times V}$ ($M_{xx} = 0$, $M_{xy} = -M_{yx}$) nonzero on all edges of $G$.

### 2.1 Normal Form, Weight Concentration, Symplectic-Spread Coloring & Boundary Closure (`proved (written proof, independently reviewed)`)

*(Independently audited by `Adversarial Proof Auditor` (`5d0cbc7c-ec18-44dc-8a13-76a049caff70`) with all edge cases $N \ge 1$, $s = 0$, and subsequence quantifiers incorporated.)*

**Theorem 2.1 (Normal Form & Weight Concentration).**
1. *(Exact $(t, u)$ normal form):* Since $\mathrm{char}(\mathbb{F}_7) = 7 \neq 2$, any alternating matrix $M$ of rank $s$ over $\mathbb{F}_7$ has **even** rank $s = 2k$ and is congruent to $\bigoplus_{j=1}^k \begin{pmatrix} 0 & 1 \\ -1 & 0 \end{pmatrix}$, yielding a map $u : V \to \mathbb{F}_7^{2k}$ such that $M_{xy} = \omega(u(x), u(y))$ for the standard symplectic form $\omega$ on $\mathbb{F}_7^{2k}$. Encoding a minimal biclique cover $(A_1, B_1), \dots, (A_b, B_b)$ of $\overline{G}$ (where $A_i \cap B_i = \emptyset$ since $\overline{G}$ is loopless) by $t : V \to \{0, +1, -1\}^b$ with $t(x)_i = +1$ on $A_i$, $-1$ on $B_i$, and $0$ otherwise gives:
   $$\{x, y\} \in E(G) \iff x \neq y \;\land\; \forall i \in [b],\; t(x)_i t(y)_i \neq -1,$$
   and $\{x, y\} \in E(G) \implies \omega(u(x), u(y)) \neq 0$.
2. *(Clique cap & Jensen weight lower bound):* By Fermat's Little Theorem over $\mathbb{F}_7$, $P_{xy} = 1 - M_{xy}^6$ satisfies $P_{xx} = 1$, $P_{xy} = 0$ on all edges of $G$, and $\mathrm{rank}_{\mathbb{F}_7}(P) \le 1 + \binom{s+5}{6} \le 1 + s^6$. Hence every clique $K$ of $G$ restricts $P$ to $I_{|K|}$, giving $|K| \le 1 + s^6$. For every sign vector $\sigma \in \{+1, -1\}^b$, $C(\sigma) = \{x \in V : t(x)_i \in \{0, \sigma_i\}\;\forall i\}$ is a clique of $G$, so $|C(\sigma)| \le 1 + s^6$. Writing $w(t(x)) := |\{i \in [b] : t(x)_i \neq 0\}| \le b$, each $x \in V$ belongs to $2^{b - w(t(x))}$ cliques $C(\sigma)$; summing over $\sigma \in \{+1, -1\}^b$ and dividing by $2^b$ yields:
   $$\sum_{x \in V} 2^{-w(t(x))} \le 1 + s^6 \implies N \le 2^b (1 + s^6) \;\text{ and }\; \overline{w} := \frac{1}{N}\sum_{x \in V} w(t(x)) \ge \log_2 \frac{N}{1 + s^6}.$$

**Theorem 2.2 (Symplectic-Spread Chromatic Bound).** *For every finite graph $G$ on $N \ge 1$ vertices with $s(G) = s = 2k$,*
$$\chi(G) \le 7^{s/2} + 1 \qquad \text{and} \qquad \alpha(G) \ge \frac{N}{7^{s/2} + 1}.$$
*Proof.* If $s = 0$, $M = 0$ forces $E(G) = \emptyset$, so $\chi(G) = 1 \le 7^0 + 1 = 2$ and $\alpha(G) = N \ge N/2$. For $k \ge 1$, identify $\mathbb{F}_7^{2k}$ symplectically with $\mathbb{F}_{7^k} \times \mathbb{F}_{7^k}$ equipped with the nondegenerate alternating bilinear form $\omega((x_1, y_1), (x_2, y_2)) = \mathrm{Tr}_{\mathbb{F}_{7^k}/\mathbb{F}_7}(x_1 y_2 - y_1 x_2)$ (nondegenerate by separability of $\mathbb{F}_{7^k}/\mathbb{F}_7$, hence isometric to the standard symplectic space of dimension $2k$). The $7^k + 1$ Lagrangian subspaces
$$W_a = \{(x, a x) : x \in \mathbb{F}_{7^k}\} \quad (a \in \mathbb{F}_{7^k}), \qquad W_\infty = \{(0, y) : y \in \mathbb{F}_{7^k}\}$$
cover all of $\mathbb{F}_{7^k} \times \mathbb{F}_{7^k}$ (every $(x, y)$ with $x \neq 0$ lies in $W_{y x^{-1}}$, and $(0, y) \in W_\infty$; $u(x) = 0$ lies in every $W_\alpha$ and may be assigned arbitrarily). Because $\omega|_{W_\alpha} \equiv 0$, each preimage $u^{-1}(W_\alpha)$ is an independent set of $G$, giving a proper coloring with at most $7^k + 1$ colors. In particular, $s = 2$ unconditionally forces $\chi(G) \le 9$ and $\alpha(G) \ge N / 9$ for all $b$ and $N$. $\square$

**Corollary 2.3 (Boundary-Regime Closure of `B56`).** *For every finite simple graph $G$ on $N \ge 1$ vertices,*
$$\log\frac{N}{\alpha(G)} \le \min\!\Big(b \log 2 + \log(1 + s^6),\;\; \frac{s}{2}\log 7 + \log(1 + 7^{-s/2}),\;\; \log N\Big).$$
*Consequently, $\log(N / \alpha(G)) = o(b + s)$ holds unconditionally as $b + s \to \infty$ along any sequence where $b = o(s)$ (including $b = o(\log N)$), $s = o(b)$ (including $s = o(\log N)$), or $b + s = \omega(\log N)$ (including bounded $N$). Along any subsequence witnessing $\limsup \frac{\log(N/\alpha(G))}{b + s} > 0$, both $b = \Theta(\log N)$ and $s = \Theta(\log N)$ must hold simultaneously.*

*Proof.* Bounded $N$ has $\log(N / \alpha(G)) \le \log N = O(1) = o(b+s)$ as $b + s \to \infty$. When $N \to \infty$: (i) $b + s = \omega(\log N)$ gives $\log(N/\alpha(G)) \le \log N = o(b+s)$; (ii) $b = o(\log N)$ forces $\log(1+s^6) \ge (1 - o(1))\log N$ by Theorem 2.1, hence $s \ge N^{1/6 - o(1)} = \omega(\log N)$, so $b = o(s)$ and $\log N \le b\log 2 + O(\log s) = o(s)$; (iii) $s = o(\log N)$ forces $b = \Omega(\log N)$ by Theorem 2.1, so $s = o(b)$ and Theorem 2.2 gives $\log(N/\alpha(G)) \le \frac{s}{2}\log 7 + O(1) = o(b)$. $\square$

### 2.2 Joint Linear-Log Corridor Audit ($b = \Theta(\log N)$ AND $s = \Theta(\log N)$)

All known construction routes in the remaining joint linear-log corridor fail simultaneously to achieve $b, s = O(\log N)$ with $\alpha(G) \le N^{1-\epsilon}$, as verified in [`checks/check_track3_b56_quotients.py`](../checks/check_track3_b56_quotients.py):

| Family | $N$ | $b(G)$ | $s(G)$ / $\mathrm{minrk}_{\mathbb{F}_7}(\overline{G})$ | $\alpha(G)$ | Exact Failure Mechanism |
|---|---|---|---|---|---|
| **Thinned $C_5^m[S]$ (`G03-REVIEW.md`)** | $\lfloor 5^{13m/25} \rfloor$ | $\le 3m = O(\log N)$ | Exponential (random sparse density $(3/5)^m$) | $\le 5^{m/2} = N^{25/26}$ | Fails $s = O(\log N)$ (`2^{25}/5^{11} < 1`, $\omega \le 24$, $K_{4,4}$-free) |
| **$\mathbb{F}_7$-Symplectic $\mathbb{P}(\mathbb{F}_7^{2k})$ (`G03-REVIEW.md`)** | $(7^{2k}-1)/6$ | $\Omega(N)$ | $2k = O(\log N)$ | $(7^k - 1)/6 = \Theta(N^{1/2})$ | $B^2 = 7^{2k-2}I + cJ$, $\dim(A)+\dim(B) \le 2k \implies |A||B| \le 7^{2k}/36$ |
| **Binary Symplectic $\{0,1\}^{2k}$ (`NEW`)** | $2^{2k}$ | $\Omega(N)$ | $2k = O(\log N)$ | $O(N^{1-\epsilon})$ | $|W \cap \{0,1\}^{2k}| \le 2^{\dim W} \implies |A||B| \le 2^{2k} = N$ for $\omega(A,B)=0$ |
| **Cubic-Norm Expander (`BOUNDARIES.md`)** | $q^3$ ($q=7^m$) | $\Omega(q)$ | Non-bilinear cubic norm | $\le \eta N$ | $\eta \le q^{3/2}/d \implies b(G) \ge (N-1-d)/(2N\eta^2) = \Omega(q)$ |
| **Even-Weight Frankl–Rödl $Y_m$ (`HELPER_COST.md`)** | $2^{m-1}$ | $\Omega(m^2) = \Omega((\log N)^2)$ | $\mathrm{minrk}_{\mathbb{F}_7} \le m$ (symmetric) | $\le (2-\epsilon)^m$ | $\eta = 1/(m-1) \implies b = \Omega(m^2)$; shifted $d = m/2 - \sqrt{m}/2$ gives $\eta = 1/\sqrt{m}$ yet Frankl–Rödl cross-intersection still forces $b = 2^{\Omega(m)}$ |
| **Random Thinned $\{0, \pm 1\}^b$ (`NEW`)** | $2^{\beta b}$ ($\beta < p$) | $\le b = O(\log N)$ | Exponential w.h.p. | $\approx N^{1-\epsilon}$ ($\omega = O(1)$) | $\Theta(N^{1+\epsilon})$ edges give probability $e^{-\Omega(N^{1+\epsilon})} \ll N^{O(N)}$ of embedding into $\Gamma_{2k}$ |
| **$V^k \cup U^k$ & Diamond (`BOUNDARIES.md`)** | $2 \cdot 7^k$ | $\le 3k$ | $\le 3k$ | $7^k = N/2$ | Bipartite: exact ratio $1/2$ (`7^{1/3}` support rate) |
| **$Q_H^1$ Exhaust & $Q_H^2$ (`computer-assisted (exact arithmetic)` + `numerical`)** | $7$ / $49$ | $\le 539m$ | $\le 49m$ | $2$ / $4$ | $Q_H^1$ max $|S|/\alpha = 3.5$ uniquely on $\langle (1,2)\rangle, \langle (1,3)\rangle$ (`computer-assisted (exact arithmetic)`); $Q_H^2$ $\langle (1,2)\rangle^2$ gives $49/4 = 12.25$ (`computer-assisted (exact arithmetic)`); $Q_H^2$ `wick` CP-SAT `c=(1,2)` reaches `|S| >= 101` (`numerical`, `101*7 = 707 < T^6`) |

- **Finite $b=6$ Skew-Symmetric `wick` CP-SAT Probe (`numerical`):** On $\{0, +1, -1\}^6$ (`729` vertices) with random skew-symmetric $B \in \mathbb{F}_7^{6 \times 6}$, greedy maximal admissible sets gave $|V| \in [148, 168]$ and exact CP-SAT $\alpha(G_t) \in [40, 49]$ (`OPTIMAL`), keeping $|V|/\alpha \in [3.306, 3.700]$ (smaller than `b=4`'s `4.222`).
- **Status of `B56` in the Joint Linear-Log Corridor (`conjecture`):** While `B56` is proved (`proved (written proof, independently reviewed)`) in all boundary regimes ($b=o(s)$, $s=o(b)$, $b+s=\omega(\log N)$), whether $\log(N/\alpha(G)) = o(\log N)$ holds universally when $b = \Theta(\log N)$ and $s = \Theta(\log N)$ remains open.

---

## 3. Non-Product Coupled Two-Check Quotient Supports (`COUNCIL.md` / `LOCAL_CHECKS.md`)

Consider non-product supports $S_n \subseteq Q_H^n$ ($n \ge 2$) with no zero-shift edges, a pinned nonzero functional $h \in (\mathbb{F}_7^n)^*$, and component-dependent 2-dim check spaces $V_x = \langle h, b_D \rangle$ on each connected component $D$ of $G_h$ (the non-induced spanning subgraph of $G_Q[S_n]$ retaining edges $\{x, y\}$ with $h(s_{xy}) = 0$), where $\mathcal{B}_D = \{b \in (\mathbb{F}_7^n)^* : b(s_{xy}) \neq 0 \;\forall \{x, y\} \in E(G_h[D])\} \neq \emptyset$. Let $L_j(n)$ denote the maximum fractional chromatic number $\chi_f(G_Q[U])$ over all nonempty supports $U \subseteq Q_H^n$ detected by a single shared $j$-dim dual subspace.

### 3.1 Exact Tightening of Control 3 & Conditional Closure (`proved (written proof, independently reviewed)`)

**Theorem 3.1 (Pinned-$h$ Control 3 Tightening).** *For every $n \ge 2$ and every nonempty pinned-$h$ two-check support $S_n \subseteq Q_H^n$ ($h \neq 0$, $\mathcal{B}_D \neq \emptyset$ on every component $D$ of $G_h$),*
$$\chi_f(G_Q[S_n]) \le L_1(n) \cdot L_2(n) \qquad \text{and} \qquad \alpha(G_Q[S_n]) \ge \frac{|S_n|}{L_1(n) \cdot L_2(n)},$$
*strictly improving `LOCAL_CHECKS.md` Control 3's general $r = 2$ factor $L_1(n)^8 L_2(n)$ to $L_1(n) L_2(n)$.*

*Proof.* Decompose $S_n = \bigsqcup_D D$ into the connected components of $G_h$. On each component $D$: if $|D| = 1$, $\chi_f(G_Q[D]) = 1 \le L_2(n)$ (any nonempty $U$ detected by a 2-dim space has $\chi_f \ge 1$); if $|D| \ge 2$, any edge $\{x, y\}$ of the **induced** subgraph $G_Q[D]$ either lies in $G_h[D]$ (hence $b_D(s_{xy}) \neq 0$, forcing $b_D \notin \langle h \rangle$) or satisfies $h(s_{xy}) \neq 0$. Thus every edge of $G_Q[D]$ is detected by the single 2-dim subspace $\langle h, b_D \rangle$, so $\chi_f(G_Q[D]) \le L_2(n)$. Using an optimal normalized fractional coloring of $G_Q[D]$, sample an independent set $I_D \subseteq D$ independently for each $D$ with $\Pr[x \in I_D] \ge 1/L_2(n)$ for all $x \in D$. Put $S' = \bigsqcup_D I_D$. In the induced graph $G_Q[S']$, there are no edges inside any $D$ (since $I_D$ is independent in $G_Q[D]$) and no edges of $G_h$ between distinct components $D \neq D'$ of $G_h$. Consequently, every edge of $G_Q[S']$ has $h(s_{xy}) \neq 0$ and is detected by the single 1-dim check $\langle h \rangle$, giving $\chi_f(G_Q[S']) \le L_1(n)$. Sampling an independent set $I' \subseteq S'$ from a normalized fractional coloring of $G_Q[S']$ with $\Pr[x \in I' \mid S'] \ge 1/L_1(n)$ for $x \in S'$ yields a distribution on independent sets of $G_Q[S_n]$ with marginal inclusion probability $\Pr[x \in I'] \ge 1/(L_1(n) L_2(n))$ for every $x \in S_n$. Thus $\chi_f(G_Q[S_n]) \le L_1(n) L_2(n)$ and $\alpha(G_Q[S_n]) \ge |S_n| / (L_1(n) L_2(n))$. (For $n=1$, $S_1$ has no zero-shift edges so $G_h$ is edgeless and $\chi_f(G_Q[S_1]) \le L_1(1)$.) $\square$

**Corollary 3.2 (Conditional Rate Collapse & Physical Code Ceiling).**
1. Because $h \neq 0$, $r_x = \dim V_x \in \{1, 2\}$, so $\sum_{x \in S_n} 7^{-r_x} \in [\frac{1}{49}|S_n|, \frac{1}{7}|S_n|]$; reaching $\sum_{x \in S_n} 7^{-r_x} = t^{n - o(n)}$ is asymptotically equivalent to $|S_n| = t^{n - o(n)}$.
2. By Theorem 3.1,
   $$\sum_{x \in S_n} 7^{-r_x} \le |S_n| \le L_1(n) L_2(n) \cdot \alpha(Q_H^{\boxtimes n}) \le L_1(n) L_2(n) \cdot t^n,$$
   and any lifted code $C_n \subseteq C_7^{\boxtimes 3n}$ supported on $S_n$ (even with arbitrary nonlinear fibers $F_x \subseteq \mathbb{F}_7^n$) has $|C_n| \le 7^n |S_n| \le 7^n L_1(n) L_2(n) \alpha(Q_H^{\boxtimes n})$.
3. **Conditional conclusion (`conjecture` premise):** Under subexponential 1- and 2-check extraction ($L_1(n) L_2(n) = e^{o(n)}$), pinned-$h$ vertex-dependent 2-dim checks $V_x = \langle h, b_D \rangle$ yield **zero asymptotic rate advantage** over ordinary independent sets in $Q_H^{\boxtimes n}$ (and fail $t^{n-o(n)}$ whenever $\Theta(Q_H) < t$). Note that $L_1(n) = e^{o(n)}$ at rate $t^{\Theta(n)}$ sits directly inside the open joint linear-log corridor of `B56` (Theorem 2.1–Corollary 2.3), so `L_1(n) L_2(n) = e^{o(n)}` remains unproved.
4. **Unconditional Companion Obstructions (`proved (written proof, independently reviewed)`):**
   - *Dense-lift Haemers ceiling (`FIBERS.md`):* Since $|C_n| / (7^n |S_n|) \ge 1/49 = e^{-o(n)}$, $|S_n| \le e^{o(n)} h_{\mathbb{F}_7}(G_Q[S_n]) \le e^{o(n)} h_{\mathbb{F}_7}(Q_H)^n$.
   - *Product / Davenport / Sidon collapse (`LOCAL_CHECKS.md` Control 2 + `M103`):* $6 r_x \ge m$ on $m$ coupled triangles, $|\mathcal{B}_{T_\Delta^3}| = 0$, $D(\mathbb{Z}_7) = 7$, and Sidon collapse at $n = 5$ in $\ker(1^n)$ block all dense/product triangle couplings.
   - *Affine-pencil / quadratic collapse (`SYSTEMATIC.md`):* Systematic $(x, f(x))$ constructions with quadratic $f$ and affine-pencil $V_x$ collapse via derivative graphs to a single shared check space $V_a$.
   - *Short-cycle list test (`CYCLES.md`):* Any family with $L, P, J = e^{-\Omega(n)} |S_n|$ must keep short-cycle shift-sum sets $U_D$ exponential to evade `CYCLES.md`'s random-row extraction lemma.

### 3.2 Explicit Non-Product 4-Component $K_7$-Star Support in $Q_H^4$ & Tagged-Pair Negative Control (`computer-assisted (exact arithmetic)`)

Verified in [`checks/check_track3_b56_quotients.py`](../checks/check_track3_b56_quotients.py):
1. **Explicit $S_4 \subset Q_H^4$ (`28` vertices, `h = (1, 0, 0, 0)`):** Pair the 4-IS $W_1 = \{w_0, w_1, w_2, w_3\}$ on coordinate $0$ with four distinct $K_7$ subcomponents $D_{\sigma_j} \subset T_\Delta^3$ on coordinates $(1, 2, 3)$ ($\sigma \in \{(1,1,1), (1,1,-1), (1,-1,1), (-1,1,1)\}$, omitting $(1,1,1)$ in the binary sign pattern). Then:
   - `28` vertices, `4` components of size $7$ ($K_7$, $21$ edges each), `0` zero-shift edges, `0` cross-edges;
   - The four compatible check sets $\mathcal{B}_{D_j} \subset \mathbb{F}_7^4$ each have exact size `84` (`12` in $\mathbb{F}_7^3$: scalar multiples of $(1,2,4)/(1,4,2)$ up to $\sigma$-signs) and are **pairwise disjoint** (zero single shared $b$ works on any two components);
   - Exact invariants: $L = 7$, $J = 4$, $P = \frac{4 \cdot 7 \cdot 84}{2401} = \frac{48}{49}$, $\alpha(G_Q[S_4]) = 4$, matching Theorem 3.1 tightly ($\chi_f(D_j) = 7 \le L_2$, $L_1(S') = 1 \implies \alpha = 4 \ge 28/(1 \cdot 7)$).
2. **Tagged-Pair Negative Control $\{0, (3, 6)\}^{2m} \times \text{tails}$ (`COUNCIL.md` / `LOCAL_CHECKS.md`):** Verified at $m = 2$ (`16` vertices, `8` single-edge components, exact $\mathbb{F}_7$ tail-span rank `2`, binary shared-rank bound $\ge 1$, exact IS size `8`) and $m = 3$ (`52` vertices, `26` components, exact $\mathbb{F}_7$ tail-span rank `3`, binary shared-rank bound $\ge \lceil 3\log_7 2 \rceil = 2$, exact IS size `26`). Local rank `1` (+ tag functional) vs linear shared rank $\ge m \log_7 2$ yields zero extraction advantage because taking one endpoint per pair already gives an independent set of size $|S|/2$.

---

## 4. Mandatory Calibration & Independent Control Summary

All checks run via `OMP_NUM_THREADS=1 ... CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error research/08_open_exploration/2026-12-31_move104-continuous-trackm-posterior-extraction/checks/check_track3_b56_quotients.py` (`exit 0`, `"status": "PASS"`):
- `calibration_suite.run_selftest()`: `PASS` (`vartheta(C_5)=2.2360679793`, `vartheta(C_7)=3.3176672104`, `vartheta(bar(C_7))=2.1099162676`, `vartheta(G_27)=9.0000000924`, `rank(I-G_27)=7`, `C_5^4` KF `25`, `W32.3` window `[2.1099162642, 2.2360679775]`).
- Independent supports (`0` extraction loss): `C_5^4` KF (`25`-IS), `G_27` (`6`-IS `{a_0..a_5}`), `C_7^2` (`10`-IS).
- `G03-REVIEW.md` / `BOUNDARIES.md` / `HELPER_COST.md` / `EXTRACTION.md` controls: $539$ non-confusable $Q_H$ pairs, $54$-coord wedge (`2401` pairs), $\mathbb{F}_7^4$ symplectic spread (`50` planes covering `2401` vectors), $\mathbb{P}(\mathbb{F}_7^{2k})$ ($k=1,2$: $B^2 = 7^{2k-2}I + cJ$), cubic-norm $\mathbb{F}_{343}$ ($\eta = 0.105263$, $b \ge 29.996$), Frankl–Rödl $Y_8$ (`rank_{F_7}(P) <= 8`, $\eta = 1/7$, $K_{16,16}$), $C_5^2$ PSD complement witness (`sum = 125`), diamond $\{0,1,2,3\}^2$ (`2^{m(x)}`), $V^k \cup U^k$ ($k=2,3$), and $7^a$-multiplicity ($p \in \{7,49,343\}$).

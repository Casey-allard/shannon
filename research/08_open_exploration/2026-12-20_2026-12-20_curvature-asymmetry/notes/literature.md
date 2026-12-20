# Literature verification for the curvature-asymmetry campaign

**Date:** 2026-12-20 (America/New_York)
**Author:** `lit-scout` (team task `task-1`; tree `tree-45e64d36cfa7deb6`)
**Scope:** independently verify Vrana arXiv:1903.01857, de Boer–Buys–Zuiddam arXiv:2404.16763v2, Mghirbi–Douglas arXiv:2610.20775, Yinan Li arXiv:2612.15316, and the Mergen "smallest superadditive pair" preprint; determine what visible sources do and do not say about $\alpha^*(C_7^{\boxtimes 2})\in\{10,11\}$; extract the exact implications of Vrana's axioms for classical spectral points.

**Convention.** "Verified" below means the arXiv abs page and the full text (HTML and/or TeX source) were fetched on 2026-12-20 and the quotation or metadata matches the fetched text. It is **not** a referee report and, unless explicitly said, I did not re-prove the paper's theorems. Claims that exist only in local repo notes or in the local master obstruction map are labelled **local** or **not located**.

---

## 0. Bottom line

1. **All four arXiv items exist and their metadata/claims match.** Vrana's axioms are literally labelled **(P1)–(P4)** in the source and are quoted verbatim in §1.1.
2. **No new classical spectral point below $\vartheta(C_7)$ was located.** Vrana's affine-cone axioms are sound and unchanged; Mghirbi–Douglas and Yinan Li construct only **entanglement-assisted** spectral objects (or EA upper bounds), and both explicitly leave $\Theta(C_7)$ and the classical spectrum untouched. Mghirbi–Douglas: "Every $\vartheta_\alpha$ dominates $\vartheta$, so the bound $\Theta_*\le\vartheta$ is not improved…". Yinan Li's full text never mentions $C_7$ or odd cycles.
3. **The Mergen preprint is real, but it is an unreviewed author-site preprint**, not an arXiv paper and not a proof of any new C7 value. Its page says **"Pending Lean validation"**, draft date **Dec 15, 2026** (updated Dec 19, 2026), no separate human review. Verified from its abstract: $12\le s^*\le 28$ and "$s^*\ge 15$ implies $\Theta(C_7)=\vartheta(C_7)$". The local map's stronger wording (an *equivalence* with a superadditive pair of total order $\le 14$, and the specific pair $(C_7,\overline{C_7})$) was **not located** in the paper's public preview; only the contrapositive direction is verified.
4. **$\alpha^*(C_7^{\boxtimes 2})\in\{10,11\}$ is not settled in any visible source located.** The bracket is $10\le\alpha^*(C_7^{\boxtimes 2})\le 11$ (classical $\alpha=10$; Beigi's $\alpha^*\le\vartheta$ and $\vartheta(C_7)^2=11.006915699\ldots$). Yinan Li's separation is on the McLaughlin graph and $Q^-(5,q)$ point graphs, not on $C_7^n$.
5. **The known classical points cannot show the target 7th-vertex curvature asymmetry.** The target is an *open* region of the $(f(C_7),f(\overline{C_7}))$ plane requiring $f(C_7)<\vartheta(C_7)$ and $f(\overline{C_7})>7/f(C_7)\ge 7/\vartheta(C_7)=\vartheta(\overline{C_7})$. Every known point has $f(C_7)\ge\vartheta(C_7)$ (local screen): $\vartheta$ sits on the boundary, while $\overline{\chi}_f$ and $\mathcal H_f^{\mathbb F}$ sit at $(7/2,7/3)$ with equal jumps $\log_2(7/6)$ on both $C_7$ and $\overline{C_7}$. Their logarithmic refinements are convex combinations that remain above $\vartheta$ at $C_7$; no interpolation of known points enters the target.

---

## 1. Verified sources

### 1.1 Péter Vrana, *Probabilistic refinement of the asymptotic spectrum of graphs*

- **Identifier:** [arXiv:1903.01857](https://arxiv.org/abs/1903.01857) (v1, submitted 5 Mar 2019); [HTML](https://arxiv.org/html/1903.01857v1); TeX source `graphspectrum.tex` fetched from <https://arxiv.org/e-print/1903.01857v1>.
- **Journal version (metadata located):** *Combinatorica* **41**(6), 873–904 (2021), DOI [10.1007/s00493-020-4324-5](https://doi.org/10.1007/s00493-020-4324-5). The exact quotations below are from arXiv v1; the numbering of Theorem 1.1 and its (P1)–(P4) labels is from the v1 TeX source.
- **Abstract (quoted excerpt):** "We show that every spectral point admits a probabilistic refinement and characterize the functions arising in this way. This reveals that the asymptotic spectrum can be parameterized with a convex set and the evaluation function at every graph is logarithmically convex. One consequence is that for any incomparable pair of spectral points $f$ and $g$ there exists a third one $h$ and a graph $G$ such that $h(G)<\min\{f(G),g(G)\}$…"

**Exact axioms.** In the v1 source, Theorem 1.1 (`\label{thm:spectralpointtoprobabilistic}`) defines, for $f\in\Delta(\mathcal G)$,
$$f(G,P):=\lim_{\epsilon\to0}\limsup_{n\to\infty}\sqrt[n]{f\big(G^{\boxtimes n}[T^n_{B_\epsilon(P)}]\big)},\qquad F(G,P):=\log f(G,P),$$
and states that $F:\mathcal G_{\mathrm{prob}}\to\mathbb R$ satisfies the following four properties, which the TeX explicitly numbers **({P}1)–({P}4)**:

> **(P1)** for any graph $G$ the map $P\mapsto F(G,P)$ is concave
>
> **(P2)** if $G,H$ are graphs and $P\in\mathcal P(V(G)\times V(H))$ then
> $$F(G\boxtimes H,P)\le F(G,P_G)+F(H,P_H)\le F(G\boxtimes H,P)+I(G:H)_P$$
> where $P_G,P_H$ denote the marginals of $P$ on $V(G)$ and $V(H)$, $I(G:H)_P=H(P_G)+H(P_H)-H(P)$ is the mutual information with $H(P)$ the Shannon entropy
>
> **(P3)** if $G,H$ are graphs, $P_G\in\mathcal P(V(G))$, $P_H\in\mathcal P(V(H))$ and $p\in[0,1]$ then
> $$F(G\sqcup H,pP_G\oplus(1-p)P_H)=pF(G,P_G)+(1-p)F(H,P_H)+h(p)$$
> where $h(p)=-p\log p-(1-p)\log(1-p)$
>
> **(P4)** if $\varphi:\overline H\to\overline G$ is a homomorphism and $P\in\mathcal P(V(H))$ then $F(H,P)\le F(G,\varphi_*(P))$

and $f$ is recovered by $f(G)=\max_{P\in\mathcal P(V(G))}f(G,P)$. Theorem 1.2 is the converse: every $F$ satisfying (P1)–(P4) gives $f(G)=\max_P 2^{F(G,P)}\in\Delta(\mathcal G)$ whose logarithmic probabilistic refinement is $F$. Vrana notes the (P1)–(P4) inequalities are affine, so the set of admissible $F$ is convex (`graphspectrum.tex` lines 348, 854).

**Other exact statements used below (same source).**
- The proof of Proposition 4.1 states: "$\alpha(H)\le f(H)$ for any graph $H$ and spectral point $f$."
- **Proposition 4.2:** "Let $G,H$ be graphs on the same vertex set $V(G)$. Then for any $P\in\mathcal P(V(G))$ we have $F(G\cap H,P)\le F(G,P)+F(H,P)$. In particular, $H(P)\le F(G,P)+F(\overline G,P)$."
- "$F(G,P)$ only depends on $G[\operatorname{supp}P]$ and $P$." (proof text, line 563).
- "For example, the Lovász theta function $\vartheta$ satisfies $\log\vartheta(G,P)+\log\vartheta(\overline G,P)=H(P)$ by [Marton]" (line 1000, citing Marton 1993). At $P=$ uniform this is $\vartheta(G)\vartheta(\overline G)=|V(G)|$ for vertex-transitive $G$.
- The introduction lists as known spectral points: $\vartheta$, $\overline{\chi}_f$, the complement of the projective rank $\overline{\xi}_f(G)=\xi_f(\overline G)$, and $\mathcal H_f^{\mathbb F}$ over any field, and says $\overline{\chi}_f$ is the maximum of the spectral points.

### 1.2 David de Boer, Pjotr Buys, Jeroen Zuiddam, *The asymptotic spectrum distance, graph limits, and the Shannon capacity*

- **Identifier:** [arXiv:2404.16763v2](https://arxiv.org/abs/2404.16763v2) (v1 25 Apr 2024; **v2 13 Jun 2026**, "Small fixes. Link to Lean repository added"). Fetched abs page and [HTML](https://arxiv.org/html/2404.16763v2).
- **Abstract claims (quoted excerpts):** the paper develops "a new theory of graph distance, that we call asymptotic spectrum distance, and corresponding limits"; "(1) We give a very general construction of non-trivial converging sequences of graphs (in a family of circulant graphs). (2) We construct Cauchy sequences of finite graphs that do not converge to any finite graph, but do converge to an infinite graph… (3) We observe that all best-known lower bound constructions for Shannon capacity of small odd cycles can be obtained from a 'finite' version of the graph limit approach… and use these to obtain a new Shannon capacity lower bound for the fifteen-cycle."
- **Specific quantitative result:** Theorem 1.6 gives $\Theta(C_{15})\ge\alpha(C_{15}^{\boxtimes 4})^{1/4}\ge 2842^{1/4}\approx 7.30139$, improving the previous $7.25584$.
- **C7 relevance:** $C_7$ occurs as the illustrative limit of the fraction-graph sequence (Figure 1, "Beginning of non-trivial sequence converging to the seven-cycle (Theorem 1.1)"). The paper states that "the Shannon capacity of any odd cycle of length at least seven" remains open. **No new C7 bound, and no new classical spectral point, is proved here.** Its relevance to this campaign is conceptual: it topologises $\Delta(\mathcal G)$ via $d(G,H)=\sup_{F\in\mathcal X}|F(G)-F(H)|$ and treats limits of graphs; it does not supply a point with $f(C_7)<\vartheta(C_7)$.

### 1.3 Nidhal Mghirbi, Seth Douglas, *The Lovász number is not alone: a continuum of Rényi points in the entanglement-assisted spectrum of graphs*

- **Identifier:** [arXiv:2610.20775v1](https://arxiv.org/abs/2610.20775) (submitted 14 Oct 2026; 35 pages, 5 figures, 1 table; quant-ph, math.CO). Fetched abs page and [HTML](https://arxiv.org/html/2610.20775v1). Page notes "Version 1.2.1 of Zenodo record"; code at `github.com/Apsiape/the-lovasz-number-is-not-alone`.
- **Abstract claims (quoted):** "Li and Zuiddam's entanglement-assisted asymptotic spectrum of graphs consists of the normalized graph parameters that are additive under disjoint unions, multiplicative under strong products and monotone under entanglement-assisted cohomomorphisms; the entanglement-assisted Shannon capacity is their pointwise minimum. To our knowledge, the Lovász number $\vartheta$ was its only known element. **We find a continuum of others.**" … "Interpolating in the order gives a family $\vartheta_\alpha$, $0\le\alpha\le2$, and we prove that every member lies in the spectrum." … "On the five-cycle the family takes every value in $[\sqrt5,5/2]$."
- **Theorem A (quoted):** "For every $\alpha\in[0,2]$, the graph parameter $\vartheta_\alpha$ belongs to the entanglement-assisted asymptotic spectrum $X(\mathcal G,\le_*)$. For $\alpha=0$, where $\vartheta_0=\vartheta$, membership is due to Li and Zuiddam."
- **Monotonicity/order:** "$\alpha\mapsto\vartheta_\alpha(G)$ is nondecreasing on $[0,2]$ and continuous on $[0,1)$"; $\vartheta_0=\vartheta$, $\vartheta_1=2^{C_{\min}}$, $\vartheta_2=\Sigma$ (minimal Holevo capacity / no-signalling simulation cost).
- **Does not improve $\Theta_*$ or touch C7:** "**Every $\vartheta_\alpha$ dominates $\vartheta$, so the bound $\Theta_*\le\vartheta$ is not improved and the conjecture $\Theta_*=\vartheta$ is untouched.**" Full-text search of the fetched HTML finds **zero** occurrences of `C_7`, `C7`, `seven-cycle`, `odd cycle`. The paper's own question "Is $\vartheta$ the least point?" is listed as open.
- **Implication:** this is a continuum in the **entanglement-assisted** spectrum, not in Vrana's classical $\Delta(\mathcal G)$. Since every member is pointwise $\ge\vartheta$, it cannot be a spectral point with $f(C_7)<\vartheta(C_7)$ and does not exhibit the target curvature asymmetry.

### 1.4 Yinan Li, *Entanglement-assisted Shannon capacity can be smaller than the Lovász theta function*

- **Identifier:** [arXiv:2612.15316v1](https://arxiv.org/abs/2612.15316) (submitted 9 Dec 2026; 26 pages; quant-ph, math.CO). Fetched abs page and [HTML](https://arxiv.org/html/2612.15316v1).
- **Abstract claims (quoted):** "We resolve this problem in the negative by introducing a new upper bound $O(G)$ on $\Theta_*(G)$. Using Hermitian fitting matrices, we upper bound $O(G)$ on the McLaughlin graph and on the point graphs of the classical generalized quadrangles $Q^-(5,q)$ for prime powers $q\ge3$, proving that $\Theta_*(G)\le O(G)<\vartheta(G)$ for all of these graphs. As consequences, $\Theta_*$ is strictly supermultiplicative under the strong product, and $O$ is incomparable with $\vartheta$. We also show that replacing the trace norm in $O(G)$ by matrix rank recovers the complex fractional Haemers bound, while replacing it by the $p$th power of the Schatten $p$-norm ($1\le p<\infty$) yields a family $O_p(G)$ containing uncountably many distinct upper bounds on $\Theta_*(G)$."
- **Verified formulas/statements from §V:**
  - $O_p(G):=\inf_{S=S^\dagger,(Q_g)}\max_{g\in V(G)}\|S\|_p^p/\|Q_gSQ_g\|_p^p$, and "$O_1(G)=O(G)$".
  - Corollary 16: "For every $1\le p<\infty$ and every graph $G$, $\Theta_*(G)\le O_p(G)$."
  - Lemma 17: "For every graph $G$ and all $1\le p<s<\infty$, $O_s(G)\le O_p(G)^{s/p}$."
  - Proposition 18: "For every graph $G$ and every $p>2$, $\vartheta(G)\le O_p(G)+|V(G)|\sqrt{2/p}\,O_p(G)^{3/2}$. In particular, $\liminf_{p\to\infty}O_p(G)\ge\vartheta(G)$."
  - $O_p$ is multiplicative ($C_{12}$), additive and normalized ($C_{14}$), and $\le_*$-monotone ($C_{15}$), so it is an entanglement-assisted spectral family.
- **C7 relevance:** full-text search finds **zero** hits for `C_7`, `C7`, `seven`, `7-cycle`, or `odd cycle`. The separation examples are the McLaughlin graph ($M$) and point graphs $G_q$ of $Q^-(5,q)$; the paper does not evaluate $O$ or $O_p$ on $C_7$, $\overline{C_7}$, or any $C_7^{\boxtimes n}$, and makes no claim about $\alpha^*(C_7^{\boxtimes 2})$.
- **Local-map attribution warning:** the master map's sentence "Yinan Li's $O_p(G)$ starts at $\vartheta_2=\Sigma(C_7)=3.5$" is **not in Li's paper**. Li's family starts at $p=1$ with $O_1=O$; $\Sigma=\vartheta_2$ belongs to Mghirbi–Douglas's family. The numerical lock $O_p(C_7)\ge3.5$ is a **local numerical/conjectural** result (Stage 37 Fork F-O; Conjecture 37-C1 is explicitly open; see §4).

### 1.5 Gökhan Mergen, *Tighter Bounds on the Smallest Superadditive Pair for the Shannon Capacity of Graphs*

- **Locations:** author page <https://www.gokhanmergen.com/agentic-information-theory/papers/shannon-capacity-superadditivity-smallest.html>; PDF <https://www.gokhanmergen.com/agentic-information-theory/papers/shannon-capacity-superadditivity-smallest.pdf>. **Not on arXiv:** arXiv API title query `all:"Tighter Bounds on the Smallest Superadditive Pair"`, phrase queries `all:"smallest superadditive"`, `all:"superadditive pair"` and author queries `au:Mergen`, `au:"Mergen, G"` returned no matching entry (run 2026-12-20).
- **Page status (quoted):** "Pending Lean validation"; "Zero-Error & Graph Capacity · Note Preprint · 2 review rounds · Updated Dec 19, 2026". The page's "How to cite" block gives: "G. Mergen, 'Tighter Bounds on the Smallest Superadditive Pair for the Shannon Capacity of Graphs,' Preprint, Agentic Information Theory, **draft of Dec. 15, 2026**." I found no "Dec 16, 2026" date on the page (the local map's "Dec 16" is not confirmed); the page also says the work "was carried out by AI agents under human direction … pending Lean 4 validation … no separate human review was performed."
- **Verified abstract claims (quoted):** "We tighten both sides of the minimum total vertex count $s^*$ of a strictly superadditive pair $(G,H)$, the minimum order $n_0$ of a complement-product counterexample satisfying $\Theta(G)\Theta(\overline G)<|V(G)|$, and the minimum order $n_\vartheta$ of a graph with $\Theta(G)<\vartheta(G)$." … "we obtain … $s^*\le28$, $n_0\le14$, and superadditivity at $\max(\Theta(G),\Theta(H))=4$"; "…$n_\vartheta\le13$"; "On the lower side, classifying all graphs on at most six vertices proves $s^*\ge12$, excludes six-vertex minimum-pair factors, reduces $s^*=12$ to eight explicit seven-vertex partners of $C_5$ (none certifiable in one shot), and **shows that $s^*\ge15$ implies $\Theta(C_7)=\vartheta(C_7)$.**"
- **Limitation stated in the public material:** the available PDF is explicitly an "End of preview … first 4 of 19 pages" with the full manuscript pending institutional review; Section IV proving Corollary 1 is not in the preview. The introduction also says the construction "leaves whether $(C_5,C_7)$ is superadditive open."
- **What this does and does not imply:** the verified implication is $s^*\ge15\Rightarrow\Theta(C_7)=\vartheta(C_7)$, equivalently $\Theta(C_7)<\vartheta(C_7)\Rightarrow s^*\le14$. The converse ($s^*\le14\Rightarrow\Theta(C_7)<\vartheta(C_7)$), the claim that this is an *equivalence*, and the specific assertion that $(C_7,\overline{C_7})$ itself is the pair if $\Theta(\overline{C_7})=\vartheta(\overline{C_7})$, were **not located** in the abstract/verified preview. Treat the local map's §5 item 2 wording as unverified extension, not as a Mergen theorem. Also note the current proven bracket is $12\le s^*\le28$, so even the implication's hypothesis $s^*\ge15$ is open.

### 1.6 Additional sources checked (context, not new C7 spectral points)

- **Salman Beigi**, *Entanglement-assisted zero-error capacity is upper bounded by the Lovasz theta function*, [arXiv:1002.2488v2](https://arxiv.org/abs/1002.2488) (2010; Phys. Rev. A 82, 010303(R)). Abstract (quoted): "we show that the Lovász theta function is an upper bound on the zero-error capacity even in the presence of entanglement between the sender and receiver." Thus $\alpha^*(G)\le\vartheta(G)$. This gives the upper half of the $\alpha^*(C_7^{\boxtimes2})$ bracket.
- **Péter Vrana, Jeroen Zuiddam**, *The asymptotic spectrum of tensors is connected*, [arXiv:2611.34664v1](https://arxiv.org/abs/2611.34664) (25 Nov 2026). Abstract claims path-connectedness of the tensor asymptotic spectrum and an interpolation method that "matches the interpolation of Vrana (2019)" for graphs. No new C7 value and no new classical point below $\vartheta$ is stated.
- **[Open Quantum Problems, C6 — Zero-error capacities and graph-capacity benchmarks](https://openquantumproblems.com/p/C6)** (curated, not peer-reviewed; fetched 2026-12-20). It lists Mghirbi–Douglas and Yinan Li (respectively 14 Oct and 9 Dec 2026) and says "The exact value of $\Theta(C_7)$ is unresolved: a gap remains below the Lovász upper bound"; it does not mention $\alpha^*(C_7^{\boxtimes2})$ or a size-10/11 entanglement-assisted code.

---

## 2. Exact implications for classical spectral points

Let $f\in\Delta(\mathcal G)$ be a classical spectral point (Zuiddam's asymptotic spectrum: additive on $\sqcup$, multiplicative on $\boxtimes$, $f(K_1)=1$, monotone for $\overline H\to\overline G$). By Vrana Theorem 1.1 its logarithmic probabilistic refinement $F(G,P)=\log_2 f(G,P)$ satisfies (P1)–(P4) (we use base-2 logs, as does Vrana's entropy normalization). Write:
- $u_7$ for the uniform distribution on $V(C_7)$ (and on $V(\overline{C_7})$);
- $S\subset V(C_7)$ any 6-element subset, $u_S$ the uniform distribution on $S$; the local map's "$P_6$" means the probabilistic graph $(C_7,u_S)$ (with $C_7[S]\cong P_6$);
- $x:=f(C_7)$, $y:=f(\overline{C_7})$.

### 2.1 The 6-vertex boundary values are universal

**Claim.** For every $f\in\Delta(\mathcal G)$ and every 6-subset $S$,
$$F(C_7,u_S)=\log_2 3,\qquad F(\overline{C_7},u_S)=\log_2 2.$$

*Proof sketch (uses Vrana + standard perfect-graph facts).* $C_7[S]\cong P_6$ and $\overline{C_7}[S]\cong\overline{P_6}$ are perfect; $\alpha(P_6)=3$, $\alpha(\overline{P_6})=\omega(P_6)=2$. For every perfect graph $H$, $\Theta(H)=\alpha(H)$ and every spectral point satisfies $f(H)=\alpha(H)$ (since $\alpha(H)\le f(H)\le\overline{\chi}_f(H)=\alpha(H)$). More directly, the value at the *uniform type* is pinned by explicit constant-composition independent sets. **The raw products are not constant-composition:** the nine words of $\{1,3,5\}\times\{2,4,6\}$ each have a 2-point type, and the eight words of $\{1,2\}\times\{3,4\}\times\{5,6\}$ each have a 3-point type; aggregate balance over the words is not the per-codeword uniform type on six vertices. Take $k$-fold powers and retain only balanced words. For $P_6$, with $k\equiv0\pmod 3$, the product code in $P_6^{2k}$ has $9^k$ words; the words in which each of the six symbols occurs exactly $k/3$ times number $(k!/(k/3)!^3)^2=9^k e^{-O(\log k)}$ (Stirling). This balanced subcode is still independent, so its $(2k)$-th root tends to $3$ and $\Theta(P_6,u_S)\ge3$. For $\overline{P_6}$, each edge of a perfect matching of $P_6$ is an independent 2-set in $\overline{P_6}$; with even $k$, the product of the three edges over $k$ coordinates gives $8^k$ independent words in $\overline{P_6}^{3k}$, and retaining those where each of the six symbols occurs exactly $k/2$ times leaves $\binom{k}{k/2}^3=8^k e^{-O(\log k)}$ independent words, whose $(3k)$-th root tends to $2$, so $\Theta(\overline{P_6},u_S)\ge2$. Since $\Theta(G,P)\le f(G,P)\le f(G)$ for every $f$ and $f(P_6)=3$, $f(\overline{P_6})=2$, both inequalities squeeze to the claimed values. Finally $F(C_7,P)$ depends only on $C_7[\operatorname{supp}P]$ and $P$ (Vrana, proof text), giving the claim. ∎

Consequently, the boundary values at all 6-vertex subsets are **the same for every spectral point**; only the value at the full 7-vertex distribution can vary. This is the sense in which the local map's "every spectral point agrees identically on $P_6$" is exactly right.

### 2.2 Concavity and the forced jump coordinates

For $C_7$ and $\overline{C_7}$ (vertex-transitive), (P1) plus averaging over $\operatorname{Aut}(C_7)=D_7$ shows that the maximum in $f(G)=\max_P 2^{F(G,P)}$ is attained at $u_7$: $F(C_7,u_7)=\log_2 x$, $F(\overline{C_7},u_7)=\log_2 y$. Also $F(G,\delta_v)=\log_2 f(K_1)=0$. Concavity along $u_7=\frac67 u_S+\frac17\delta_v$ gives the weak universal bounds
$$\log_2 x\ge\tfrac67\log_2 3,\qquad \log_2 y\ge\tfrac67\log_2 2,$$
i.e. $x\ge3^{6/7}=2.564254\ldots$, $y\ge2^{6/7}=1.811447\ldots$ (much weaker than the known $\Theta$ lower bounds).

Define the **7th-vertex jumps**
$$j(f):=F(C_7,u_7)-F(C_7,u_S)=\log_2(x/3),\qquad
\bar j(f):=F(\overline{C_7},u_7)-F(\overline{C_7},u_S)=\log_2(y/2).$$
Then $j(f),\,\bar j(f)\ge0$ because $x\ge\alpha(C_7)=3$ and $y\ge\alpha(\overline{C_7})=2$. Vrana's Proposition 4.2 at $P=u_7$ gives
$$H(u_7)=\log_2 7\le F(C_7,u_7)+F(\overline{C_7},u_7)=\log_2(xy),\qquad\text{i.e. }xy\ge7,$$
and subtracting the six-vertex boundary identity $\log_2 3+\log_2 2=\log_2 6$ gives the **exact jump-sum constraint**
$$j(f)+\bar j(f)\ge \log_2(7/6)=0.222392421336448\ldots\ \text{bits}.$$
Moreover $\bar\chi_f$ is the maximum of all spectral points, so $y\le\bar\chi_f(\overline{C_7})=7/3$; monotonicity (P4) with the cohomomorphism $\overline{C_7}\le C_5$ gives $y\le f(C_5)\le\bar\chi_f(C_5)=5/2$.

### 2.3 The Lovász point and the target window

For $\vartheta$:
$$\vartheta(C_7)=\frac{7\cos(\pi/7)}{1+\cos(\pi/7)}=3.3176672073940954\ldots,\qquad
\vartheta(\overline{C_7})=1+\sec(\pi/7)=2.1099162641747427\ldots,\qquad \vartheta(C_7)\vartheta(\overline{C_7})=7$$
(the last is Vrana's quoted Marton identity at $u_7$). Hence
$$j(\vartheta)=\log_2\frac{\vartheta(C_7)}{3}=0.14520667721773134\ldots,\qquad
\bar j(\vartheta)=\log_2\frac{\vartheta(\overline{C_7})}{2}=0.07718574411871687\ldots,$$
with $j(\vartheta)+\bar j(\vartheta)=\log_2(7/6)$ and $xy=7$: $\vartheta$ is the **self-dual boundary point**.

Now suppose a hypothetical spectral point $f$ satisfies $x=f(C_7)<\vartheta(C_7)$. Then Prop. 4.2 forces
$$y\ge\frac7x>\frac7{\vartheta(C_7)}=\vartheta(\overline{C_7}).$$
Since $x$ cannot go below the certified lower bound, the currently allowed target region is
$$x\in[\,3.2588407547461085,\;3.3176672073940954\,),\qquad \frac7x\le y\le\frac73,\qquad y\le f(C_5)\le\begin{cases}2.2360679775\ldots=\sqrt5 & \text{if }f(C_5)=\sqrt5,\\ 2.5 & \text{otherwise}.\end{cases}$$
In jump coordinates this is precisely the **target curvature asymmetry**:
$$j(f)\in[\,0.11939635489897457,\;0.14520667721773134\,),\qquad
\bar j(f)\in[\,\log_2(7/6)-j(f),\;\log_2(7/3/2)=\log_2(7/6)\,],$$
with $\bar j(f)\ge0.10299606643747351$ at the current certified lower endpoint $x=3.2588407547461085$ (and $\bar j\le\log_2(\sqrt5/2)=0.16096404744368126$ if $f(C_5)=\sqrt5$). At $x=3.29$, $y\in[2.1276595745,2.3333333333]$ and $\bar j\in[0.0892673381,0.2223924213]$; at $x=3.25884$, $y\in[2.1480035841,2.3333333333]$. In words: a point beating $\vartheta$ must be **flatter than $\vartheta$ on $C_7$** ($j<j(\vartheta)$) and **steeper than $\vartheta$ on $\overline{C_7}$** ($\bar j>\bar j(\vartheta)$), with total jump at least $\log_2(7/6)$. The local map's numerical ranges in MASTER_OBSTRUCTION_MAP §4 agree with these computations.

### 2.4 Known classical points do not lie in the target region

Let the known-point values be the ones recorded in local state (Step 20/21 screens): $\vartheta$ at $(3.3176672,2.1099163)$; $\bar\chi_f$ at $(7/2,7/3)$; $\mathcal H_f^{\mathbb F}$ at $(7/2,7/3)$ over every field/division ring (local Thm 34-T2.2, `STAGE34_REPORT.md`: $\mathcal H_f^D(\overline{C_{2k+1}})=(2k+1)/k$); projective rank at $x=3.5$. The resulting jumps are:

| point | $(f(C_7),f(\overline{C_7}))$ | $j(f)$ (bits) | $\bar j(f)$ (bits) | $j+\bar j$ | in target? |
|---|---:|---:|---:|---:|---|
| $\vartheta$ | $(3.3176672074,2.1099162642)$ | $0.1452066772$ | $0.0771857441$ | $\log_2(7/6)=0.2223924213$ | boundary only ($x=\vartheta$) |
| $\bar\chi_f$ | $(3.5,7/3)$ | $\log_2(7/6)=0.2223924213$ | $\log_2(7/6)=0.2223924213$ | $2\log_2(7/6)=0.4447848427$ | no ($x>\vartheta$, both jumps $>\vartheta$'s) |
| $\mathcal H_f^{\mathbb F}$ | $(3.5,7/3)$ (local) | $0.2223924213$ | $0.2223924213$ | $0.4447848427$ | no |

Why no known point works:
1. **All known points have $x\ge\vartheta$** (local screen; Step 20/21). The target requires the strict opposite $x<\vartheta$.
2. $\bar\chi_f$ and $\mathcal H_f^{\mathbb F}$ have **equal** jumps $\log_2(7/6)$ on hole and antihole, both *larger* than $\vartheta$'s. They are above $\vartheta$ on both coordinates and are not an asymmetric hole-vs-antihole deformation.
3. **Logarithmic-refinement mixtures/interpolation of known points stay above $\vartheta$.** If $F_t=(1-t)F_f+tF_g$ with $f,g$ known, then at $u_7$: $F_t(C_7,u_7)=(1-t)\log_2 f(C_7)+t\log_2 g(C_7)$. Since every known point has $f(C_7)\ge\vartheta(C_7)$, this is $\ge\log_2\vartheta(C_7)$, with equality only if both are $\vartheta$ (and on a vertex-transitive graph, the value is the geometric mean of the endpoint values). This is Vrana's convex parameterization/log-convexity; the local "no-mixture" note (Step 21 `spectral_synth/README.md`) states the same. In particular $f_{1/2}(C_7)=\sqrt{\vartheta(C_7)\cdot(7/2)}=3.407614\ldots>\vartheta(C_7)$.
4. **A new point with $x<\vartheta$ must be a genuinely new extreme point of $\Delta(\mathcal G)$**, not a convex/log-convex refinement of the listed points. Local Step-20 state uses exactly this phrasing; the external literature search in §1 found no such point.

Caveat: the local list "every known spectral point has $x\ge\vartheta$" is a **local** synthesis, not a theorem quoted from any 2026 arXiv paper. In particular the values $\mathcal H_f^{\mathbb F}(C_7)=7/2$ and $\mathcal H_f^{\mathbb F}(\overline{C_7})=7/3$ are local theorems/computations (the latter from Stage 34); I did not re-derive them from an external primary source. One earlier local summary (`socratic_step21_breakthrough/spectral_synth/README.md` line 41) listed $\mathcal H_f^{\mathbb F}(\overline{C_7})$ only as $y\in[2,7/3]$, whereas Stage 34 `Thm 34-T2.2` / `STAGE34_REPORT.md` and later Step-22/23 notes state the exact value $7/3$ over every field and division ring; the table uses the latter and labels it local. The $\vartheta$-pair and the $\bar\chi_f$-pair are standard.

---

## 3. Status of $\alpha^*(C_7^{\boxtimes 2})=10$ or $11$

- **Bracket.** $\alpha^*(C_7^{\boxtimes2})\ge\alpha(C_7^{\boxtimes2})=10$ (local Lean theorem `alpha_c7_pow2` in RESULTS.md). Beigi's theorem gives $\alpha^*(G)\le\vartheta(G)$; hence
  $$\alpha^*(C_7^{\boxtimes2})\le\lfloor\vartheta(C_7)^2\rfloor=\lfloor 11.006915699018139\ldots\rfloor=11.$$
  So the only possibilities are $10$ and $11$. For $C_7$ itself, $\alpha(C_7)=3\le\alpha^*(C_7)\le\lfloor\vartheta(C_7)\rfloor=3$, so $\alpha^*(C_7)=3$.
- **No visible source settles it.** Yinan Li (2612.15316) has zero occurrences of $C_7$/$C7$/seven/odd cycle and gives no value on $C_7^{\boxtimes2}$; his strict $\Theta_*<\vartheta$ graphs are the McLaughlin graph and $Q^-(5,q)$ point graphs. Mghirbi–Douglas (2610.20775) has zero occurrences of $C_7$ and only says the pentagon [order 1] family fills $[\sqrt5,5/2]$. de Boer–Buys–Zuiddam is classical. arXiv API queries for "entanglement-assisted" with "odd cycle"/"independence number", "entanglement-assisted Shannon capacity", and Web searches for $\alpha^*(C_7^2)$ returned no relevant paper. The Open Quantum Problems C6 page does not mention $\alpha^*(C_7^{\boxtimes2})$.
- **Local status.** `research/08_open_exploration/2026-12-20_classical-spectral-point-vs-entanglement/README.md`: Beigi gives the $\le11$ bound; "no explicit dimension $\le4$ POVM code of size 11 and no strengthened exclusion was found in this pass. So $\alpha^*(C_7^2)>10$ is not decided here." Treat $10$ vs $11$ as open in the visible record as of 2026-12-20. A size-11 entanglement-assisted code would give $\Theta^*(C_7)\ge\sqrt{11}=3.3166247903554$, within $0.0010424$ of $\vartheta(C_7)$.

---

## 4. Explicit gaps: verified source claims vs local-map items

| Item | Status | Evidence / comment |
|---|---|---|
| Vrana (P1)–(P4), Theorem 1.2, Prop. 4.2, support dependence, Marton identity | **verified** | arXiv:1903.01857v1 TeX/HTML, fetched 2026-12-20 |
| P1 + perfect 6-vertex subgraphs $\Rightarrow$ universal boundary values $\log_2 3,\log_2 2$ | **derived here** | combination of Vrana with perfect-graph facts and explicit uniform-type codes (§2.1) |
| $\vartheta(C_7)\vartheta(\overline{C_7})=7$, jumps $0.1452066772$, $0.0771857441$ | **verified/derived** | Vrana quoted Marton identity + direct arithmetic; agrees with local map |
| Known points list and "every known point has $f(C_7)\ge\vartheta$" | **local synthesis** | Step 20/21 state docs; external Vrana intro only lists the families, not C7 values |
| $\bar\chi_f(C_7)=7/2$, $\mathcal H_f^{\mathbb F}(C_7)=7/2$, $\mathcal H_f^{\mathbb F}(\overline{C_7})=7/3$ (all fields) | **local** | RESULTS.md, STAGE34_REPORT.md Thm 34-T2.2; not re-proved here |
| "$\Theta(C_7)<\vartheta(C_7)$ is equivalent to a superadditive pair of total vertex count $\le14$" | **not located** | Mergen abstract only verifies $s^*\ge15\Rightarrow\Theta(C_7)=\vartheta(C_7)$ (contrapositive: gap $\Rightarrow s^*\le14$); converse not stated in verified material |
| "specifically $(C_7,\overline{C_7})$ itself if $\Theta(\overline{C_7})=\vartheta(\overline{C_7})$" | **not located** | absent from Mergen abstract/preview; paper only says $(C_5,C_7)$ superadditivity is left open |
| Mergen date "Dec 16, 2026" | **not confirmed** | page says "Updated Dec 19, 2026"; citation says "draft of Dec. 15, 2026"; no arXiv record found |
| Mergen preprint content | **located, unreviewed** | author site, Note Preprint, "Pending Lean validation", 4-of-19-page public preview |
| "Yinan Li's $O_p(G)$ starts at $\vartheta_2=\Sigma(C_7)=3.5$" | **not in Li / conflation** | Li: $O_1=O$, $p\in[1,\infty)$; $\vartheta_2=\Sigma$ is Mghirbi–Douglas. $O_p(C_7)=3.5$ is local numerical/conjectural (Conj 37-C1 open) |
| $\liminf_{p\to\infty}O_p\ge\vartheta$ | **verified** | Li Proposition 18 |
| "Mghirbi–Douglas every $\vartheta_\alpha\ge\vartheta$" | **verified** | paper text: "Every $\vartheta_\alpha$ dominates $\vartheta$…"; nondecreasing in $\alpha$; $\vartheta_0=\vartheta$ |
| $\alpha^*(C_7^{\boxtimes2})\in\{10,11\}$ | **open; no external source found** | bracket from Beigi + $\alpha=10$; local campaign says not decided |
| Local map's "exact Vrana affine-cone signature (exp90)" derivation script | **not located** | only summary in MASTER_OBSTRUCTION_MAP §4; the numerical ranges there were re-derived and agree, but any extra LP inequalities from "all exact co-homomorphisms" are unverified here |

---

## 5. Bottom-line facts that affect novelty claims

- No verified external paper of 2026 constructs a **classical** spectral point $f\in\Delta(\mathcal G)$ with $f(C_7)<\vartheta(C_7)$; the 2026 continuum constructions are in the **entanglement-assisted** spectrum and evaluate to $\ge\vartheta$ pointwise (Mghirbi–Douglas) or separate only other graphs (Yinan Li).
- The Vrana affine-cone route is real and exact, but the known points' values make the target a genuinely new region: $(x,y)$ must satisfy $x<\vartheta(C_7)$, $y>7/x$, and the jump pair must be $(j,\bar j)$ with $j<j(\vartheta)$ and $\bar j>\bar j(\vartheta)$. No known/constructed point in the located literature does this.
- The Mergen preprint is the only new superadditive-pair item. It is a pending-validation author preprint; its verified C7 statement is a conditional: proving $s^*\ge15$ would settle $\Theta(C_7)=\vartheta(C_7)$ (contrapositive: $\Theta(C_7)<\vartheta(C_7)\Rightarrow s^*\le14$). It does not prove that hypothesis, and its current bracket is $12\le s^*\le28$. The local map should be corrected on the "equivalence" and on the "Dec 16" date unless the full 19-page manuscript (not in the public preview) is obtained and read.
- The local attribution of $\vartheta_2=\Sigma(C_7)=3.5$ to Yinan Li's $O_p$ should be corrected: it conflates Li's $O_1=O$ family with Mghirbi–Douglas's order-2 quantity.
- $\alpha^*(C_7^{\boxtimes2})$ remains open between 10 and 11 in the visible record; no novelty claim should say otherwise.

---

### Source URLs (all fetched 2026-12-20)

- <https://arxiv.org/abs/1903.01857> · <https://arxiv.org/html/1903.01857v1> · <https://arxiv.org/e-print/1903.01857v1>
- <https://arxiv.org/abs/2404.16763v2> · <https://arxiv.org/html/2404.16763v2>
- <https://arxiv.org/abs/2610.20775> · <https://arxiv.org/html/2610.20775v1>
- <https://arxiv.org/abs/2612.15316> · <https://arxiv.org/html/2612.15316v1>
- <https://www.gokhanmergen.com/agentic-information-theory/papers/shannon-capacity-superadditivity-smallest.html> · <https://www.gokhanmergen.com/agentic-information-theory/papers/shannon-capacity-superadditivity-smallest.pdf>
- <https://arxiv.org/abs/1002.2488> · <https://arxiv.org/abs/2611.34664> · <https://openquantumproblems.com/p/C6>

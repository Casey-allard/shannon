# Fixed trees of contacts can pass the independent-coordinate tests

B68 shows that using different codes for different starting words loses exponentially. Here all starting, intermediate and ending words are in **one code**. We show that a further obstacle persists for any fixed tree of weighted contacts, including walks. The proof changes the [earlier feedback analysis](../2026-12-27_move97-localized-extraction/SUBCODES.md) from counting expansion of neighborhoods to the joint law of endpoints under a specified interaction.

Use $Q=P^2/w$ as in [TILT](TILT.md), with diagonal $a$, row sum $w=7/T$. Fix a tree $G$ with $s$ vertices, $e=s-1$ edges. For a code $C$ in dimension $n$ write
$$
 Z_C(E)=\frac1{|C|}\sum_{(x_v)\in C^s}
 \mathbf1_E((x_v))\prod_{uv\in G} Q^{\otimes n}(x_u,x_v)
$$
for an event on ordered tuples of words. Repetitions are permitted. The reference law $\pi$ on one coordinate starts a root uniformly and samples children conditionally independently by the stochastic transition $Q/w$. Its mass at a letter tuple is $\prod_{uv\in G}Q(x_u,x_v)/(7w^e)$.

**Theorem.** Take any attainable rate $aT<R\le\Theta(C_7)$, including the unknown limiting capacity. For each fixed tree and any events specified in advance with $\pi^{\otimes n}(E_n)\le e^{-cn}$ for some $c>0$, there is a sequence of actual codes of rate tending to $R$ with
$$
 Z_C(E_n)\le (|C|/T^n)^e e^{-\Omega(n)}.
$$
The same estimate holds for **every** subcode $C'$ with $|C'|/|C|=e^{-o(n)}$, replacing $C$ by $C'$ on both sides. A subexponential list with bounded tree sizes and common $c$ is allowed. The codes can simultaneously attain the spectral moment limits of [MOMENTS](MOMENTS.md).

In contrast, for every code
$$
 Z_C(\text{all})\ge (|C|/T^n)^e.
$$
Indeed let $W=Q^{\otimes n}[C,C]$ and $\bar d$ its average row sum, at least $|C|/T^n$ by the constant mode. Sample the root proportional to its row sum and move to children by the row-normalized $W$. Each vertex has that stationary law. For $s\ge2$ the ratio of the unnormalized walk measure (including $1/|C|$) to this tree probability on positive tuples is
$\bar d\prod_v d(x_v)^{\deg(v)-1}$, where $d$ is the row sum. Jensen and convexity of $d\log d$ give mean log ratio at least $e\log\bar d$. The single-vertex case is immediate.

## Random translations and delayed separation

Use the $m$-level independent translations in MOMENTS with a block code of size $M$ and length $d$, $n=dm$. Put $\rho=M/T^d$ so $a^d/\rho\le e^{-\gamma d}$ for a fixed $\gamma>0$ eventually. Work with the sum over all assignments of leaf labels to the $s$ vertices, recording the partition of vertices into equal path prefixes after each level. The partition only refines. There are polynomially many histories in $m$ at fixed $s$, since there are at most $s-1$ splitting levels.

For a level with no split and $b$ current classes, there are at most $M^b$ choices of the children, because each class chooses just one child. The translated block values are independent uniform letters of the block alphabet across classes. After identifying classes the interaction graph is connected. Use any $b-1$ edges of a spanning tree and bound the remaining $s-b$ edges by $a^d$ apiece. Each spanning edge contributes $(w/7)^d$ in expectation by peeling leaves. Charging a factor $1/M$ at each level accounts for the normalization. Relative to the target $\rho^e$ that level therefore contributes at most
$$
 M^{b-1}(w/7)^{d(b-1)}a^{d(s-b)}/\rho^e=(a^d/\rho)^{s-b}.
$$
At a splitting level the crude bound $M^{s-1}a^{de}/\rho^e$ is $e^{O_s(d)}$. All translations on different levels are independent for fixed paths. Hence late separation, meaning that the partition has not become discrete by level $\lfloor\eta m\rfloor$ for fixed $\eta>0$, costs $e^{-\Omega(n)}$ relative to $\rho^{me}$, absorbing the polynomial count and the $e^{O_s(d)}$ overhead.

For earlier separation condition on the first $\lfloor\eta m\rfloor$ levels. In the remaining levels the weighted letters are exactly independent with law $\pi$ per axis after normalization. Indeed each vertex has its own fresh translation and the tree weights divide by their mean $(w/7)^e$ per site. Every prefix contributing positive weight is in the support of the reference law. If $p_*$ is its smallest positive one-site atom, the conditional reference probability of the event is at most $e^{-cn}p_*^{-\eta n}$. Choose $\eta>0$ small enough to keep this exponentially small. Combining the two parts bounds the expectation of $Z_C(E_n)$ as claimed with exponential slack. Markov and a union bound permit simultaneous selection, including the moment bounds. Passing to an arbitrary subcode costs at most $(|C|/|C'|)^{e+1}$ in the relative estimate by nonnegativity.

## Sharp threshold and control for typical starting words

For one edge the event of identical endpoints has reference probability $(a/w)^n$ and actual mass $a^n$. Thus the strict threshold $R>aT$ cannot be relaxed in the general statement.

Fix a root and a tree with $e\ge1$. Write $r=|C|/T^n$. When $Z_C(E)\le r^e e^{-cn}$, the fraction of roots whose unnormalized event sum exceeds $r^e e^{-cn/2}$ is at most $e^{-cn/2}$. The fraction $\delta$ with total sum below $r^e e^{-cn/4}$ satisfies $(\delta r)^e\le r^e e^{-cn/4}$ by restricting all vertices to that subcode and applying the lower bound. Outside these two exceptional sets the event probability normalized at that particular root is at most $e^{-cn/4}$.

## What this rules out

For a single edge take any fixed deviation from the table $Q/(7w)$. Independent-coordinate concentration makes it an allowed event. Thus the unmodulated case $\alpha=\beta=0$ of [JOINTTYPE](JOINTTYPE.md) can be approached by the weighted pairs throughout rate-preserving subcodes, even for sequences attaining the actual capacity. For two edges this applies to the entire ordered triple with the same middle word, and for any fixed number of steps to the full trajectory. A union bound and diagonal selection allow all fixed tolerances and all fixed tree sizes along one sequence.

The result only concerns tests specified independently of the sampled code. It does not give total variation approximation of the whole tuple law, or assert the same property on exact finite maximizers. A useful next test must use code-dependent structure or a statistic whose reference event is not exponentially rare. A cyclic interaction requires separate analysis since its last edge is not sampled by the reference transition. Fixed cycle **totals** already have the competing terms in MOMENTS.

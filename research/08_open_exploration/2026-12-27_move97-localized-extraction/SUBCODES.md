# Can one discard a small exceptional component?

**Written proof, independently reviewed.** The [covering construction](EXPANSION.md#a-construction-that-defeats-the-proposed-margin) includes a small auxiliary family. A response would be to take an arbitrary subcode retaining $e^{-o(n)}$ of the words before optimizing the coordinate order. The following argument challenges even that response. It does not claim anything about exact optimizers.

There is a sequence of codes of root rate approaching $\Theta(C_7)$ in which **every** sequence of such subcodes has $\liminf F>0.72$, where $F$ is the minimum mean full-line fraction in [the expansion test](EXPANSION.md). The new ingredient is an exponentially large set of independent choices of tree, with a uniform estimate on the number of bad choices for each mark set. Here is the construction.

## A random permutation of a feedback tree

Use any fixed block length $d$ divisible by five. Take a maximum block code of size $M=A_d\ge367^{d/5}$ and $m$ levels, so $N=dm$. Permute all $N$ coordinate positions uniformly before grouping them into successive blocks, then choose the independent translations as in the covering proof. Fix a mark set $S$ with at least $N/4$ marks and use uniform probability on the bulk observers $z$. Write
$$W(S)=\mathbb E_z X(z)^2/(\mathbb E_z X(z))^2,$$
where $X$ counts hits. Its mean over observers is the number of words times the relative volume of one box, independent of all random choices.

For fixed grouping, the earlier second-moment calculation gives
$$\mathbb E_{\rm shifts}W(S)\le P_m^{-1}+(7/2)^d\sum_{l=0}^{m-1}P_l^{-1},\qquad
P_l^{-1}=\left(\frac{(7/2)^d}{M}\right)^l(2/3)^{Z_l},$$
where $Z_l$ counts marks in the first $dl$ positions. In a random permutation the expected product of $dl$ factors drawn without replacement from weights $2/3$ on marks and $1$ elsewhere is at most $(11/12)^{dl}$. Indeed write each factor as $2/3+\mathbf 1_{\rm unmarked}/3$, expand, and bound the probability of $j$ specified positions all unmarked by $(3/4)^j$.

Thus $\mathbb E P_l^{-1}\le[(77/24)^d/M]^l$ with ratio strictly less than one since $(77/24)^5<367$. For each fixed $d$ there is a constant $K_d$ independent of $S,m$ such that $\mathbb E W(S)\le K_d$.

## Controlling the exceptional trees uniformly

Fix $0<\epsilon<1$ and take $h=\lceil\epsilon N\rceil$ header positions. Assign **every** word of an optimal $h$-code its own independent permuted feedback tree. Write $H=A_h\ge3^h$. The resulting code has exactly $HM^m$ words. Each pair either has distinct separated headers or separates at the first differing message symbol.

For fixed $S$ the probability a tree has $W(S)>e^{\epsilon N}$ is at most $K_d e^{-\epsilon N}$. Put $l=\lceil H e^{-\epsilon N/2}\rceil$, exponentially large in $N$. The chance that some qualifying $S$ has at least $l$ bad trees is at most
$$2^N\binom Hl(K_d e^{-\epsilon N})^l\le 2^N(eK_d e^{-\epsilon N/2})^l,$$
which tends to zero. Fix a family with no such failure.

Now let $D$ be any subcode retaining fraction $a\ge e^{-\epsilon N/4}$. For each qualifying $S$, bad trees carry less than $e^{-\epsilon N/2}$ of the original code, which is at most $a/2$ for sufficiently large $N$. Thus some good tree retains at least $a/2$ of its words. This tree may depend on $D,S$. Its restricted hit function $X_D$ has mean at least $a/2$ times the original mean and second moment no greater than the original second moment. Cauchy–Schwarz gives covered bulk fraction at least $(a/2)^2 e^{-\epsilon N}$. The union over the whole subcode projects onto at least that much of the bulk.

## Order and limit

Write $n=N+h$. After $h+\lceil N/4\rceil$ steps in any order, remaining log growth is at most $h\log7+\epsilon N+2\log(2/a)$. The chord estimate gives
$$F(D)\ge1-\frac{h+\lceil N/4\rceil}{n}
-\frac{h\log 7+\epsilon N+2\log(2/a)}{n\log(7/6)}.$$
For fixed $d,\epsilon$ this proves a bound $3/4-O(\epsilon)-o(1)$ when $a\ge e^{-\epsilon N/4}$.

Fix $\epsilon=1/1000$ **before** choosing the sequence. Take $d\to\infty$ through multiples of five and choose $m$ sufficiently large at each $d$ for the union bound. Since $M^{1/d}\to\Theta$ and $H^{1/h}\to\Theta$, the full code approaches capacity. Every sequence retaining $e^{-o(n)}$ eventually satisfies the fixed fraction requirement. Its limiting lower bound is at least
$$\frac{3/4-\epsilon(\log7+1)/\log(7/6)}{1+\epsilon}>0.72,$$
using $\log7<2$ and $\log(7/6)>1/7$. Sending the header fraction to zero independently of the retained fraction would be unjustified. A different sequence for each fixed smaller $\epsilon$ can approach the constant $3/4$.

**Control.** The pentagon cannot be excluded by the original all-code test. This derivation uses the five-position C7 witness and the explicitly checked inequality $(77/24)^5<367$. No graph-universal bound or numerical inference is involved. Independent review checked the order of the choice of $d,m,\epsilon,D,S$, and the passage from a full-tree second moment to an arbitrary retained family.

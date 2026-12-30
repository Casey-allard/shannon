# A single deletion works for all tensor powers

The [random-sign test](../G156.md) allows a response on a small exceptional set. The fixed library in [Matrix Face](MATRIX_FACE.md) also assumes the test is specified before sampling. Here the full scalar test may depend on every requested value, even on arbitrarily many copies. The argument uses actual separated words throughout, avoiding the endpoint relaxation in B45.

Let $c=\Theta(C_7)$, $T=\vartheta(C_7)$, $g=\log(7/c)$, $b=b_*$ from [Information Cost](KEY_INFORMATION.md), $a=b/g$ and $r=1/(1-a)$. Write $\mathcal F$ for the endpoint face and $\mathcal Q$ for the bandlimited laws of [G154](../G154.md). Norms use counting measure.

**Theorem.** For **every** sequence of separated codes $C_n$ with $M=|C_n|=c^{n+o(n)}$, there are $U_n\subseteq C_n$ with $|U_n|/M\to1$ and $\epsilon_n\to0$ such that for every $k\ge1$ and every $p\in\mathcal F_{nk}$,
$$
 \|p|_{U_n^k}\|_r\le \exp[-k(bn+a\log M-\epsilon_n n)]. \tag{1}
$$
In particular the exponent per letter is $a\log7$. The same set works even for joint laws that do not factor. For minimizing sequences the exponent is sharp already at $k=1$.

## An absolute information bound

For uniform $X$ on any true-rate sequence of length $N$ and any finite channel to $Z$,
$$
 d_F(X|Z)\ge bN+a I(X;Z)-o(N). \tag{2}
$$
Indeed [coding and reusing the labels](KEY_INFORMATION.md#coding-the-labels) gives actual true-rate codes of normalized cost at most
$d_F(X|Z)/(N+I(X;Z)/g)+o(1)$ by a diagonal choice of copy count and slack. This uses no estimate on $d_F(X)$ itself. If $I=0$ use the definition of $b$. Taking $Z=X$ gives $b+a\log c\le\log T$ since point masses cost $N\log T$ by the atom cap and products of the [one-site maximizer](PHASE_KEY.md). Thus $a\le\log T/\log7<1$.

## Arbitrary arrangements with one pooled marginal

The use of types is related to [Vrana’s probabilistic refinement](https://arxiv.org/abs/1903.01857). Here the empirical law is taken over separated blocks and their groupings. We do not assume that the face cost defines a point of the asymptotic spectrum.

For each $n$, consider a finite list of laws $\nu_j$ on $C_n^{k_j}$ with arbitrary positive integer lengths. Let $m_j$ be the average of their $k_j$ one-block marginals. Give the laws positive weights $t_j$ summing to one, and suppose $m=\sum t_j m_j$ has entropy $\log M-o(n)$. Then
$$
 \sum_j\frac{t_j}{k_j}\big[d_F(\nu_j)+aH(\nu_j)\big]
 \ge bn+a\log M-o(n). \tag{3}
$$
All data may vary with $n$. For fixed $n$ approximate probabilities and weights by rationals as accurately as needed. The cost is continuous on each finite simplex by mixing candidate face laws with a small uniform component, which increases divergence by at most minus log the retained weight.

Choose $L$ large with $L_j=Lt_j/k_j$ integers and every $L_j\nu_j$ integral. Independently in each group take the uniform law on arrangements of $L_j$ tuples of exact empirical law $\nu_j$. Flatten the resulting $L$ blocks, then apply an independent uniform permutation $Z$ of the blocks. The result $X$ is exchangeable with fixed empirical law $m$, so it is uniform on the full type class by transitivity of permutations. Distinct sequences differ in a separated block, hence form a code in length $nL$. Multinomial counts give, as $L$ grows for the fixed data,
$$
 H(X)/L\to H(m),\qquad H(X|Z)/L\to\sum_j(t_j/k_j)H(\nu_j).
$$
Given the permutation, permute the product of the optimizing tuple face laws in the same way. This is still a face law. Its cross entropy per block is exactly $\sum_j(t_j/k_j)[H(\nu_j)+d_F(\nu_j)]$. Choose $L$ separately for each $n$ to make both entropy errors vanish. Now $X$ has true rate. Subtract the conditional entropy and apply (2), obtaining (3). No estimate uniform in the alphabet size for the multinomial error was needed.

## Removing the exceptions

Fix $\delta>0$. Start with the uniform mass on $C_n$. While a law $\nu$ on any power of the remaining support has
$$
 [d_F(\nu)+aH(\nu)]/k < bn+a\log M-\delta n,
$$
subtract the largest possible multiple of its average marginal from the remaining mass, recording the law and multiplier. At least one word disappears each time. If total mass removed is $s>0$, the normalized removed law has maximum atom at most $1/(Ms)$ and entropy at least $\log M+\log s$. Thus even $s=\exp(-o(n))$ along a subsequence is impossible, by (3) with the recorded multipliers divided by $s$. At most $Ms$ words disappeared. For fixed $\delta$ this gives an exponentially small exceptional fraction (with no explicit exponent). A diagonal choice of $\delta\downarrow0$ gives the desired core. Finally on $U_n^k$,
$$
 \inf_\nu [D(\nu\Vert p)+aH(\nu)]=-\log\|p|_{U_n^k}\|_r
$$
by normalizing the restricted $r$th powers, with infinite cost for zero norm. This proves (1).

For sharpness take an optimizing face law for a minimizing code. Its mean negative log probability on the core is at most $(\log M+bn+o(n))/(1-o(1))$ by nonnegativity. The power mean dominates the geometric mean, giving the reverse exponent.

## A test using only subsets

By finite LP duality, (1) ensures for **every** $S\subset U_n^k$ of positive size there exists $q\in\mathcal Q_{nk}$ with
$$
 7^{nk}q(x)\ge e^{k(bn-\epsilon_n n)}(M^k/|S|)^a\qquad(x\in S). \tag{4}
$$
Indeed Hölder bounds $p(S)$ by the reciprocal right side, then use the [majorant dual](MATRIX_FACE.md#the-full-dual). Conversely (4) bounds the $j$th largest restricted atom by $e^{-k(bn+a\log M-\epsilon_n n)}j^{-1/r}$. Summing powers costs at most $(1+k\log M)^{1/r}=e^{o(nk)}$ uniformly in $k$.

Write $e=b-\log(T/c)$. At subset size $M^k\exp(-nkh)$ the height in (4) beats the sum of normalized column tests, whose height on the set is $T^{nk}/|S|$, by a factor $\exp[nk(e-(1-a)h-o(1))]$. Thus positive excess requires **simultaneous pointwise coverage** on every such subset for $0<h<e/(1-a)$, on every true-rate sequence after a common deletion. One high peak cannot suffice. To rule out positive excess it suffices to violate this requirement on a single true-rate family for every possible core, allowing the power to depend on the core.

At $e=0$ the column test already suffices. This includes exact pentagon and keyed pentagon products with $b=0$. No graph-complement identity or assumption on Haemers capacity enters. The theorem does not exclude $c<T$ with $e=0$, and gives no numerical improvement by itself.

# The joint cost of class 1 witnesses

[B85](G25-REVIEW.md) can hide an address at a failed row. The [list inequality](WITNESS_LISTS.md) permits arbitrary overlaps but pays up to $2k\log2$ nats for the subset of rows. That can swallow the entire gain on small witnesses. Here we randomize the subset on the word side and recover most of its information cost by changing the path geometry. The remaining cost is small enough to test even **one** distinct true interior per sampled row. Unlike the [matching bounds](MATCHING_LIFT.md) there is no incident load condition.

## Statement

Under the terminal escape hypothesis, keep the sampled sets and outside reports $U$ of [PRODUCT_FLAGS](PRODUCT_FLAGS.md). Put $c=1/(Tu)$, $v=1-u$, $s=T-1$. Independently mark each row of class 1 in $K$ with fixed probability $a\in(0,1)$, independently of all observations given the word. Mark no other rows. Denote the set of marked rows by $M$, and put $m_*=\mathbb E|M|=ak/3+o(k)$.

Let $L$ be any randomized label obtained from $X,U,M$ such that $(M,L)$ determines a set of outside positions silent in $U$. Use $N$ for its expected size and $B$ for the expected number at endpoints, counting each position only once. The label can be just the union. Set
$$
 J_L=I(X;L\mid U,M)+I(U;L\mid X,M),\qquad
 \psi(a)=\frac{h_2(ac)/c-h_2(a)}a-\log(T/2).
$$
For every fixed $0<p<1/3$,
$$
 \begin{aligned}
 J_L&\ge B\log(1/v),\\
 J_L+m_*\psi(a)&\ge (N-B)\log\frac{s(1-p)}2+B\log\frac{sp}{v^2}-o(k).
 \end{aligned} \tag{1}
$$
If every selected site is an interior, use $\log(s/2)$ per site directly. The joint information in (1) allows arbitrarily dependent selections and any number of candidate sites.

## Proof

The first line follows from [G26](G26-REVIEW.md) conditional on $M$, since reports given the word still follow the original product law. For the second use the near-saturated vectors of [RESAMPLING](RESAMPLING.md). They have at most $o(k)$ remaining gain in twice expected log overlap.

Use orthogonal copies indexed by the entire label $Z=(M,L)$. On the word and test sides give them amplitudes $\sqrt{P(Z\mid X)}$ and $\sqrt{P(Z\mid U)}$ respectively. At each marked path position use separate orthogonal unit vectors for letters 1 and 6 and their normalized sum for the test. Each positive word amplitude there requires one of these letters. The squared gain is $T/2$ on active rows and $s/(2v^2)>T/2$ on inactive rows. This handles the rare inactive endpoints without changing the sampling rule. At the specified outside positions use the silent edge representation of G26 with parameter $p$. At these positions every contributing word is nonzero and the test is silent. Other sites retain the original vectors. As in MATCHING_LIFT, common summands preserve separations and orthogonality of distinct outside strings.

On a supported pair, sum the nonnegative contributions and use Jensen with the conditional law $P(Z\mid X,U)$. In twice log overlap the amplitude cost is exactly
$$
 \mathbb E\log\frac{P(Z\mid X,U)^2}{P(Z\mid X)P(Z\mid U)}
 =I(X;M\mid U)+J_L
$$
since $I(U;M\mid X)=0$. One can keep only the specified set as the second label by conditional data processing. Thus the argument needs only finite labels.

By conditional subadditivity, $H(M\mid U)\le\sum_i\mathbb E h_2(aP(C_i=1\mid U))$. The posterior class mass approaches $c F_i$ in mean over rows, and the expected number of active rows is $k/(3c)+o(k)$. Hence
$$
 I(X;M\mid U)\le (k/3)[h_2(ac)/c-h_2(a)]+o(k).
$$
Subtract $m_*\log(T/2)$ for the path gain and apply the outside overlap formula, proving (1). The expansion
$$
 \psi(a)=\log(2u)+(1-c)a/2+O(a^2)
$$
is for the numerical coefficient. All vanishing errors above take the code limit at fixed $a$.

## What would contradict escape

With $a=1/100$, $\psi(a)<0.10659$. The [rational margins](checks/walk.py) give these consequences, all up to $o(k)$.

* If $N\ge m_*$ and all sites are interiors then $J_L\ge 0.04082\,m_*-o(k)$.
* If $N\ge m_*$ and $B\le N/100$ then $J_L\ge 0.00791\,m_*-o(k)$ using $p=0.01$.
* With no purity condition, $J_L+m_*\psi(a)\ge 0.05585 N-o(k)$ by the two cases of G26. Thus $N\ge2m_*$ already implies $J_L\ge0.00511\,m_*-o(k)$.

For an observer-only rule $L=L(U,M)$ the cost is $H(L\mid X,M)$. For a deterministic choice of true interiors based on $X,M$ it is $H(L\mid U,M)$. For example let each class 1 word specify one true interior per row and take the union on marked rows. If each site receives at most a fixed number $d$ of assignments, collisions cost at most $a(d-1)m_*/2$ in expectation by the pair bound. For sufficiently small fixed $a$ depending on $d$, even this **unlabeled union** must have positive conditional entropy per sampled row. When assignments coincide extensively, (1) uses the actual union size without promising a linear lower bound on it.

This tests joint descriptions whose marginal entropies may be large. It leaves open how much of a collection of changing explanations can be compressed while retaining the required union size.

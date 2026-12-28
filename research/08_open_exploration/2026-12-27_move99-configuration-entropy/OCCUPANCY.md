# One test must account for most successes

The final observation in [B84](G24-REVIEW.md) compares the count of firing blocks for diffuse ORs. The actual constants give a stronger restriction without a Poisson assumption.

Suppose each flag is approximated to vanishing mean error by the OR of Boolean tests on disjoint sets of reports **within** the row. There is no restriction across rows. They can be arbitrary tests, provided their firing count $N$ is observable from $U$ and the firing indicators are independent given $X$. All probabilities below include a uniform choice of row and the sampled sets.

**Claim.** Among class 3 words a positive fraction must have a constituent test with conditional firing probability exceeding $0.59$. In particular disjoint ORs of conjunctions of literals cannot approximate the flags. The same is true for tests whose accepting sets have no two patterns differing in exactly one bit, including exact Hamming weights, parity on all their inputs and arbitrary signed linear equalities with all coefficients nonzero.

## Proof

Given a word let $p_j$ be the firing probabilities and $p=1-\prod_j(1-p_j)$. By [PRODUCT_FLAGS](PRODUCT_FLAGS.md) and the approximation, $p$ approaches $\pi_c$ in probability in either interior class. The event of exactly one firing is observable from the reports. Since the conditional class distribution given reports approaches the reference given the flag in mean variation, the two ratios
$$
 \Pr(N=1\mid C=c)/\Pr(N\ge1\mid C=c),\quad c=2,3,
$$
differ by $o(1)$. Indeed the numerator jointly with class $c$ equals $q^1_c\Pr(N=1)+o(1)$, and similarly for the denominator. The limiting joint denominators are positive.

At fixed $X$ with $0<p<1$ write $x_j=-\log(1-p_j)$ and $x=\sum x_j$. Independence gives
$$
 \Pr(N=1\mid X)= (1-p)\sum_j(e^{x_j}-1).
$$
This is at least $(1-p)x$. Hence the class 2 ratio is at least
$$
 -(1-\pi_2)\log(1-\pi_2)/\pi_2-o(1)>0.893-o(1).
$$

Suppose all $p_j\le a=0.59$. For $a<p<1-(1-a)^2$ convexity maximizes the sum by putting $-\log(1-a)$ in one term and the remainder in a second. Indeed moving mass from a smaller positive term to a larger unsaturated one increases the sum. Thus the ratio at this word is at most
$$
 B(p)=\frac{1-p}{p}\left(\frac{a}{1-a}+\frac{1-a}{1-p}-1\right).
$$
Class 3 has limiting success probability $\pi_3$ strictly in this interval, with $B(\pi_3)<0.882$. Even allowing the ratio one on exceptional words, the limiting lower fraction with a larger constituent probability is at least $(0.893-0.882)/(1-0.882)>0.09$. Here the weighting by success probabilities changes the class 3 fraction by $o(1)$ since $p\to\pi_3$ in mean.

For the listed rules a nonconstant test at a word has probability at most $u<0.555$. For a conjunction choose one necessary random literal. For a test with no adjacent accepting patterns, condition on all but one random bit. At most one value succeeds. A certain firing forces $p=1$, which is negligible in class 3. This contradicts the claim.

This test uses only the conditional flag and class laws. A broad accepting set can evade it. [SUCCESS](SUCCESS.md) uses geometry for a different case in which the controlling location is recoverable on success.

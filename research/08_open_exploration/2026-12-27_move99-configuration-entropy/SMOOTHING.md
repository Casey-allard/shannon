# What a noisy copy of all reports reveals

Under [THINNING (2)](THINNING.md) and [SELECTORS](SELECTORS.md), let $S=1-U$ denote the full vector of silence indicators. Keep the sampled sets and selector $J$ with $H(J\mid X)+H(J\mid U)=o(k)$. All quantities condition on the sampled sets, averaging afterwards. The projection hypothesis is $g_+=o(m)$.

**Claim.** Let $W$ independently mark each silence with probability $u$. Apply an independent channel to each bit of $W$ to obtain $Z$. The channels may depend on $J$ and site, with the chi-squared divergences between rows in both directions uniformly bounded. Then
$$
 I(C,F;Z,J)=o(k).
$$
There is no restriction on the number of reports, reuse or subsequent processing. In particular this holds for a fresh copy of $S$ through independent binary symmetric noise with any fixed crossover
$$
 (1-u)/(2-u)<a<1/2 .
$$
Use output-one probabilities $a$ and $a+(1-2a)/u$ given the two values of $W$. Only one such copy is asserted at a time.

[B83](G23-REVIEW.md) passes the distributional tests at large cost. Here we extract more from the tests themselves without assuming small joint variation distance. [Thresholds](THRESHOLDS.md) also use the physical cost.

## Coupling proof

The true complementary marks $V$ obey
$$
 I(C,F;V,J)=o(k),\quad
 \Delta_J=\mathbb E D(P_{V\mid U,J}\Vert R_U)\le\Delta+H(J\mid U)=o(k)
$$
by SELECTORS with an empty heavy list. The ideal law $R_U$ has independent coordinates with probabilities $q_i=uS_i$.

Condition on $U,J$. In order, maximally couple the conditional Bernoulli probability $p_i=P(V_i=1\mid U,J,V_{<i})$ with $q_i$. Equivalently, given the entire actual string, generate each $W_i$ with independent fresh randomness from the corresponding conditional coupling given $V_i$. The conditional law of $V_i$ given both pasts still has parameter $p_i$, so $W_i$ has parameter $q_i$ given both pasts. This proves the required product marginal.

Given $U,J,V$ let $r_i$ be the mismatch probability. Averaging its square over $V_i$ given $U,J,V_{<i}$ gives
$$
 \begin{cases}
 (p_i-q_i)^2/p_i & p_i>q_i,\\
 (p_i-q_i)^2/(1-p_i)&p_i<q_i,\\
 0 & p_i=q_i.
 \end{cases}
$$
For $q_i=0$ absolute continuity forces equality. Otherwise each relevant denominator is at least $\min(u,1-u)$. Pinsker and the chain rule give $\mathbb E\sum_i r_i^2\le\Delta_J/(2\min(u,1-u))$.

For a channel with rows $L_0,L_1$, the coupled output law given $U,J,V$ at site $i$ is $(1-r_i)L_{V_i}+r_i L_{1-V_i}$. Its divergence from $L_{V_i}$ is at most $r_i^2\chi^2(L_{1-V_i}\Vert L_{V_i})$. Conditional products make these costs additive. Comparing to the product of the reference rows given $V,J$ proves $I(U;Z\mid V,J)=o(k)$. As $F$ is determined by $U$, this gives $I(F;Z,J)=o(k)$.

The marginal $(F,U,J,Z)$ is unchanged when generating $W,Z$ afresh from $U,J$. For the fresh experiment use $I(C;Z,J\mid F)\le I(C;U\mid F)+H(J\mid U)=o(k)$ by [PRODUCT_FLAGS](PRODUCT_FLAGS.md). This avoids assuming that the coupled sample was fresh given the classes.

## Polynomial consequence

For every fixed $d$ and polynomials $f_{i,J}$ of degree at most $d$, bounded by one in absolute value **on the entire Boolean cube**, we have
$$
 k^{-1}\sum_i|\mathbb E[(F_i-\rho)f_{i,J}(S)]|=o(1).
$$
Indeed the analogous expression on the noisy copy vanishes by Pinsker, convergence of marginal means and $\sum_i I(F_i;Z,J)\le I(F;Z,J)+\operatorname{TC}(F)=o(k)$. Multilinearize first. Conditional on $S,J$ every monomial expectation is the product of the factors $a+(1-2a)S_i$ on its distinct variables. Interpolate at zero from $d+1$ fixed distinct allowed noise levels. The absolute sum of interpolation coefficients is a constant. This also applies to scores uniformly approximable to arbitrary fixed accuracy by such bounded-degree families.

## Why the channel matters

For the information estimates alone take $k$ fair bits as the address of the only silence among $2^k$ sites and let the actual marks be identically zero. The divergence is $-\log(1-u)$ and the actual marks give no information. Ideal marks reveal the address with probability $u$. This example only tests the one-sided divergence argument. It does not satisfy the heptagon hypotheses.

# Arbitrarily weighted thresholds with bounded reuse

Work under the same putative $g_+=o(m)$ as [SELECTORS](SELECTORS.md), with the same sampled sets, $J$ and silence bits $S=1-U$. Thus $H(J\mid X)+H(J\mid U)=o(k)$. Take expectations over the sampled sets after conditioning throughout. For each $J$ consider
$$
 D_i=\sum_j a_{ij} S_j-t_i,\qquad P_i=\mathbf1\{D_i\ge0\}.
$$
All coefficients and thresholds may depend on $J$. Each input has nonzero coefficient in at most a fixed $B$ rows. There is no bound on width, signs, ratios between weights or the number of random inputs in a row.

**Claim.** $\mathbb E\sum_i\mathbf1\{P_i\ne F_i\}=o(k)$ is impossible. Unlike the weak prediction claim for [bounded polynomials](SMOOTHING.md), this concerns approximation to vanishing error. It includes majority, OR, lexicographic rules representable by a threshold, and thresholds on the reports themselves.

[B83](G23-REVIEW.md) cautions that the mark laws alone omit the physical cost. We use that cost to show many independent endpoint fluctuations among the largest relevant weights. The choice of a prefix is cheap because its last interior is always silent.

## 1. Recover a fixed prefix in correlation tests

Assume vanishing error and sample a uniform row $i$. Order its support by decreasing absolute weight with fixed tie breaking. Denote its number of silences by $N$. Use the true marks, then the independent ideal marks of probability $u$ at each silence. Every score bounded by one using $i,J$ and the row's marks, with optional independent coins, satisfies
$$
 \mathbb E[(F_i-\rho)\,{\rm score}]=o(1)
$$
in both experiments. Indeed [SMOOTHING](SMOOTHING.md) gives the true mark information and the conditional divergence $\Delta_J$ **before** smoothing. As in [THINNING](THINNING.md), the sum of row divergences is at most $B\Delta_J$ by the product reference chain rule. Use Pinsker. The sets are fixed given $J$ and the flag is known given $U$.

By [sparse inversion](PARITY_EXCLUSION.md#4-inverting-a-sparse-random-sample), the same conclusion holds for any score on the exact silences restricted to $N=l$, for each fixed $l$. No tightness is needed for a single coefficient. Use $P_i-\rho$ on this layer. Outside prediction errors the product is bounded below by $\min(\rho,1-\rho)^2$ on the layer. Hence $N\to\infty$ in probability.

Fix $r\ge1$. We can also use the **first $r$ exact silence positions and independent half-thinning of every subsequent silence** in the score, returning zero when $N<r$. To prove this, retain ideal marks with probability $t/u$ until $r$ marks are retained, then with probability $1/(2u)$ thereafter. This is possible since $u>1/2$. For $0<t<u$ the correlation is
$$
 t^r\sum_{n\ge r}c_{k,n}(1-t)^{n-r},\quad |c_{k,n}|\le {n-1\choose r-1}.
$$
Here $n$ is the true rank of the last retained prefix position. Sum the signed scores over all choices of the other $r-1$ positions, averaging the independent tail test. The coefficients are independent of $t$. Along any subsequence take simultaneous limits at fixed $n$. The majorant gives local uniform convergence on $|1-t|<1$. The limit vanishes on an interval so every coefficient vanishes. In particular $c_{k,r}=o(1)$, the desired assertion.

## 2. Many endpoints in every sufficiently long prefix

At fixed $X,J$ discard zero letters from the ordered row. Let $L$ be the remaining length and $b_1\ge\cdots\ge b_L>0$ its absolute weights. Call a row bad at $h$ if $L\ge h$ and fewer than $h/6$ of its first $h$ letters are endpoints.

For all rows simultaneously append to $J$ a list recording only on bad rows the position of the last interior among these $h$ letters, with a special symbol otherwise. Denote the enlarged variable by $Q$. It is known from $X,J$. Given $U,J$ each entry has at most $h+1$ possibilities since this interior is among the first $h$ **silences**. By the conditional slack identity in SELECTORS,
$$
 \mathbb E G_Q\le g_++H(J\mid X)+H(J\mid U)+k\log(h+1).
$$
In each recorded row take the original support up through the recorded position. It contains at least $5h/6$ interiors and fewer than $h/6$ endpoints, regardless of the zeros. This support is fixed given $Q$. Group the [JOINT_TILT](JOINT_TILT.md) marginal divergences there by convexity, weighting by conditional probabilities of nonzero letters. The resulting endpoint frequency is at most $1/6$ against the reference $1/3$. Thus each recorded prefix contributes at least a constant times $h$. Each site is charged at most $B$ times. Consequently
$$
 \Pr(\text{bad at }h)\le O_B((\log(h+1)+o(1))/h)
$$
with a uniform error numerator. Sum over $h=r,2r,4r,\ldots$. Except with probability $O_B((1+\log r)/r)+o(1)$ every prefix of length $l\ge r$ has at least $l/12$ endpoints, using the preceding dyadic length. Also $L\ge r$ with high probability by step 1.

## 3. The true margin cannot concentrate near zero

On these good rows define
$$
 A^2=r b_r^2+\sum_{j>r} b_j^2 .
$$
The squared weight on endpoints is at least $A^2/12$. Indeed cap every weight at $b_r$, integrate counts above each squared level, and use the prefix estimate.

Temporarily draw fresh reports given $X$, holding $J$ fixed. The variance of $D_i$ is at least $u(1-u)A^2/12$. Its fourth moment is bounded by a constant times its second moment squared, uniformly in the offset. For the centered sum expand by independence, using the fixed Bernoulli fourth moment bound on individual summands and the six pair terms per unordered pair. Add the mean using $(x+y)^4\le8(x^4+y^4)$. Cauchy–Schwarz on $D_i^2$ above half its expectation now gives absolute constants $\delta,c>0$ such that $\Pr(|D_i|\ge\delta A\mid X,J)\ge c$ under fresh reports.

The mean divergence of the actual reports given $X,J$ from fresh ones is $I(U;J\mid X)\le H(J\mid X)$. The same bounded reuse argument as in step 1 transfers the event to the actual reports with $o(1)$ average error. For all sufficiently large fixed $r$ the event with a good row and $N\ge r$ thus has probability bounded below by a positive constant as $k\to\infty$.

## 4. A signed test

Use the exact first $r$ silences plus twice the half-thinned tail to estimate the weighted sum. Subtract $t_i$ and return its sign, zero at ties or when $N<r$. Conditional on the inputs, the error is a symmetric sum of independent fair signs times the tail weights. Therefore the expected score always has the weak sign of $D_i$, and vanishes if $D_i=0$.

On the event in step 3 normalize the error by $A$. Its coefficients have squared sum at most one and maximum at most $1/\sqrt r$, since the $r$th silence is no earlier than the $r$th nonzero letter. The error lies strictly between $-\delta$ and $\delta$ in normalized units with probability bounded below uniformly for large $r$. To see this, test with $\phi(x)=(1-x^2/\delta^2)_+^4$. Replace fair signs one by one with standard Gaussians. Taylor expansion to second order cancels the first two moments, and the bounded third derivative gives total error at most $C_\delta\sum |b_j/A|^3\le C_\delta/\sqrt r$ over the tail. A centered Gaussian of variance at most one gives expectation at least $\mathbb E\phi(G)>0$ for standard normal $G$.

By symmetry this probability lower bounds the magnitude of the expected sign on that event. Hence the correlation with $P_i-\rho$ is bounded away from zero. Replacing $P_i$ with $F_i$ costs $o(1)$, contradicting step 1. Fix $r$ sufficiently large **before** taking $k$ to infinity.

This proof does not derive threshold structure for the posterior flags. Unbounded reuse also remains outside the argument, both for the conditional divergences and for the prefix charges.

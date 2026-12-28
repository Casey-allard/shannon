# Stationary partners and separation of successful forecasts

[B70](../../2026-12-27_move99-configuration-entropy/WALKS.md) concerns unfiltered tree counts. [Prescribing marginals](../../2026-12-27_move99-configuration-entropy/BALANCE.md) by general edge weights need not preserve positivity in the operator order. Here we rescale the two ends of each edge by the same function. This preserves positivity, gives exact uniform marginals on large subcodes and controls all path lengths without multiplying a loss at each step.

## Uniform walk

Use the sets $J,D$, matrix $W$, scale $s$ and hypotheses of [OUTSIDE](OUTSIDE.md). Except for cuts of probability $e^{-\Omega(s)}$, the following holds. Allow **any** subcode $U$ chosen after the cut with $\log(|C|/|U|)=o(s)$. The estimates are uniform given an upper bound of that order on the loss. There is a symmetric stochastic PSD matrix $S$ on $U$ with exactly the support of $W[U,U]$. Starting uniformly on $U$, at every prescribed lag $h\ge1$ the probability of distance below $cs$ on $D$ is $e^{-\Omega(s)}$, for an absolute $c>0$ independent of the lag.

Indeed set $A=W[U,U]$. We have
$$
 T^{-n}\mathbf1\mathbf1^\top\preceq A\preceq I
$$
by the product constant mode and compression to separated words. Minimize
$$
 \tfrac12\sum_{x,y} A_{xy}e^{t_x+t_y}-\sum_x t_x.
$$
The positive diagonal alone gives coercivity and strict convexity. At the minimum $d_x=e^{t_x}$ solves $d_x(Ad)_x=1$. Set $S=\operatorname{diag}(d) A\operatorname{diag}(d)$. Then $0\preceq S\preceq I$ by stochasticity and symmetry. Since $d^\top A d=|U|$ and $A^2\preceq A$,
$$
 \mathbb E_U d\le (T^n/|U|)^{1/2}=e^{o(s)},\qquad
 \mathbb E_U d^{-2}\le1.
$$
At either stationary endpoint, $d>e^{\eta s}$ thus costs exponentially small probability for each fixed $\eta>0$.

Write $H=H_D$ as in OUTSIDE. By (2) there and Markov, take a cut with $\operatorname{tr}(WH)/|C|\le e^{-b s}$ for fixed $b>0$. Restriction costs at most $|C|/|U|$ in the normalized sum by entrywise nonnegativity. Truncate both endpoint factors at $e^{\eta s}$ with $2\eta<b$. This proves $\operatorname{tr}(SH[U,U])/|U|\le e^{-\Omega(s)}$. For any lag replace $S$ by $S^h\preceq S$ since the test is PSD. Removing the distance weight as in OUTSIDE proves the assertion.

Even different good steps on a common $U,D$ work when their one-step estimates have a common exponent. For a product of length at least two use Hilbert–Schmidt Cauchy–Schwarz at the ends and operator contraction in the middle to bound
$$
 |\operatorname{tr}(S_1\cdots S_h H_U)|
 \le \sqrt{\operatorname{tr}(S_1^2 H_U)\operatorname{tr}(S_h^2 H_U)}
$$
where $H_U=H[U,U]$. The sequence of matrices must be prescribed independently of the realized path.

## A test for any fixed forecast

Now take $v=2/5$. Fix $\epsilon>0$. For $a\in\mathbb Z_7^J$ let $C_a$ be the words matching $a$ in at least $(1/7+\epsilon)k$ positions of $J$. Uniformly in the forecast and the cut,
$$
 \|W[C_a,C_a]\|\le e^{-b_\epsilon k}. \tag{1}
$$
Translate the forecast to zero. Write $K=K_{2/5}$. The difference $P-K$ is strictly positive on frequencies $\pm1,\pm2$ and zero on the other three modes. By [the supported perturbation](../../2026-12-27_move99-configuration-entropy/JOINTTYPE.md#step-1-uniform-marginals-with-exponential-errors) take symmetric $B$ supported on equality and adjacency with diagonal $\mathbf1_{x=0}-1/7$ and zero compression on those three modes. For small real $z$,
$$
 K\preceq P+zB+L z^2 I
$$
for a fixed $L$ by the Schur complement. Tensor on $J$, using $P$ elsewhere. The majorant restricts to a diagonal matrix on the code. Its entries on $C_a$ are at most $\exp(k(z\epsilon+L z^2))$ for small negative $z$. This proves (1). One can likewise prescribe a different bounded mean-zero score on each site and demand mean score at least $\epsilon$. The construction of $B$ is linear and its norm is uniform for bounded scores.

## Forecasts cannot remain close

At each vertex $x\in U$ let $m_x$ be a subprobability distribution on forecasts successful on $x$. This permits discarding all failures. Sample marks independently given the words. A shared seed independent of the walk is also allowed by conditioning on it. At every prescribed positive lag, the probability of two present marks within Hamming distance $\tau k$ is $e^{-\Omega(k)}$ for small fixed $\tau=\tau(\epsilon)>0$. This estimate needs only $\Delta_U=n\log T-\log |U|=o(k)$ and any fixed cut.

Indeed put $f_a(x)=m_x(a)\mathbf1_{\{d_x\le e^{\eta k}\}}$. By PSD Cauchy–Schwarz, $S^h\preceq S$ and (1),
$$
 f_a^\top S^h f_b \le
 \sqrt{(f_a^\top S f_a)(f_b^\top S f_b)}
 \le e^{2\eta k-b_\epsilon k}\|f_a\|_2\|f_b\|_2 .
$$
Sum over ordered forecast pairs at distance at most $\tau k$. Their maximum degree including self is bounded by $\exp(k(h_2(\tau)+\tau\log 6))$, with $h_2$ binary entropy in nats. Choose the exponent below $b_\epsilon/2$ and $2\eta<b_\epsilon/2$. Use $2uv\le u^2+v^2$ and $\sum_a\|f_a\|_2^2\le |U|$. Divide by $|U|$ and discard the two exceptional endpoints only once. The same argument allows different predictors at the two ends.

## Simultaneous consequence

At hypothetical theta rate, if the five-word count falls strictly below the discrete benchmark in the sense of [BATCH](BATCH.md), a positive fraction of linear cuts admit noisy exterior forecasts with mean accuracy at least $1/7+3\epsilon$ for some $\epsilon>0$. Take $D=J^c$ and intersect with the good cuts. A positive fraction $U$ of words have mean accuracy at least $1/7+2\epsilon$ under their own exterior noise. On each such word success at threshold $1/7+\epsilon$ has probability bounded below. Condition each mark on this success. This conditioning uses the true letters for mathematical selection. They remain hidden from the original predictor.

On any prescribed tree of at most $e^{cs}$ vertices, draw a uniform root in $U$, then use independent transitions $S$ down the branches and these marks. Every vertex is uniform in $U$. Reversibility gives the lag law on every path. With exponentially high probability, simultaneously for small enough $c>0$,

* all pairs of vertices differ on at least $cs$ exterior sites and their successful forecasts differ on at least $\tau k$ sites,
* every edge changes only by ones outside $J$, has at least $0.079k$ twos inside $J$ and no threes,
* every pair at graph distance two has at least $0.051k$ twos and $0.063k$ threes inside $J$.

For the last two claims use [SHIFT](SHIFT.md). For a path $x,y,z$ of length two the density relative to a uniform center in $C$ and two independent normalized rows there, on triples in $U$, is
$$
 (|C|/|U|)d_xd_y^2 d_z r_y^2 .
$$
Truncate large $d$ at the stationary vertices and large $r_y$ at the center at $e^{\eta s}$, using $\sum_C r_y^2\le |C|$. The loss on the remainder is absorbed by SHIFT for sufficiently small $\eta$. The single-edge version uses $(|C|/|U|)d_x d_y r_y$. Union bound over all vertex pairs.

## Even the mean prediction vectors move

Let $p_i(x)$ be the seven probabilities of guessing letter $i$'s value given the true exterior $x_E$, averaging over its observation noise **before** conditioning on success. For the same tree one may require
$$
 \sum_{i\in J}\|p_i(x)-p_i(y)\|_1\ge \tau k/24
$$
for every two vertices. Indeed draw independent uniform numbers on $[0,1]$, one per site, shared by both endpoints. Sample guesses using the cumulative distributions in a fixed letter order. At each vertex the independent site guesses have mean accuracy at least $1/7+2\epsilon$, so fail with exponentially small probability. The mismatch probability on a site is at most the sum of the six cumulative boundary displacements, at most six times the one-norm there. If the displayed inequality fails, the mean mismatch count is below $\tau k/4$ and the chance of more than $\tau k$ mismatches is exponentially small. This would yield two close successful marks with conditional probability tending to one. Apply the shared-seed estimate and the tree union bound. The auxiliary guesses need only the one-site marginals, even when the original predictions use one common noisy tape.

This constrains predictions under actual localized contacts. It does not imply that one forecast fails on the other word, that a typical tree supplies enough five-tuples, or that the upper endpoint changes.

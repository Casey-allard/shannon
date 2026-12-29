# B147 · The joint law of the two global triples

[Wiring](POOLS.md) · [Cancellation](CANCELLATION.md) · [Norm certificate](NORM.md) · [Checks](../checks/root_law.py)

B146 counted hidden cancellations without measuring the other pool. Here we retain the board values and signs on both triples at once. The key change from a count of Fourier types is to sample whole triples **before** taking absolute values, so the physical observations need no Fourier positivity.

## Statement

Use the B131 ensemble and $a(d)$ of [B144](LINES.md). At each board take the two incident global triples with that board distinguished, recording all five differences and all six incidence signs. Order the other two positions in each by socket order. Denote the empirical law over the $m$ roots by $M_d$. There is a selected B131 sequence satisfying B141, B144 and B146 for which, for every fixed $\epsilon>0$,
$$
 \sum_{d:\|M_d-\pi\|_1>\epsilon}a(d)\le e^{-c_\epsilon m},\qquad c_\epsilon>0 .
$$
The probability $\pi$ starts with five independent boards of law $\kappa=K/(7/T)^3$ and six independent fair signs. Reweight by
$$T^2L(S_1)L(S_2),$$
where $S_i$ is the signed sum of the three port values in pool $i$ ($22$ and $25$). This is normalized even conditional on the center. Each leaf has zero Fourier coefficient at both nonzero magnitudes in the support of $\widehat L$, by [B129](ANNEAL.md#exact-sign-average). Girth makes the five boards distinct.

With $A_i$ the event $S_i\ne0$ and $C_i$ the event of B146 cancellation, the interval checks give
$$
 \begin{aligned}
 .5038241 &< \pi(A_2)=\pi(A_1)<.5038242,\\
 .4585712 &< \pi(C_1)<.4585713,\\
 .5042150 &< \pi(A_2\mid C_1)<.5042151 .
 \end{aligned}
$$
These are weighted empirical conclusions for differences, not counts of independent words. In particular the two triples are dependent. The first marginal alone excludes the specific B145 example, whose restored off-zero weight is dominated by product laws with activity $2/7$ and $1-T/7$ by [B142](PLATEAU.md). [B148](MATCHED.md) tests how much of this progress survives a change of example.

## Integral for the unexposed matching

Give every permutation pool its own probability vector $q$ on magnitudes $0,1,2$, uniform on the simplex, and three independent uniform unit phases $\zeta_j$. Use the limiting shares $s$ in [B131](POOLS.md), constant within each pool. At a board slot and its partner row slot use respectively
$$
 X_j=q_j^{1-s}P_j^s\zeta_j,\qquad
 Y_j=(q_j/P_j)^s\overline{\zeta_j}.
$$
For $n$ remaining sockets the phase integral kills unequal counts. At common counts $n_j$ the simplex integral is $2\prod n_j!/(n+2)!$. Multiplying by $\binom{n+2}2$ gives exactly the reciprocal multinomial, the probability of matching the magnitudes. The product of all correction factors is $e^{o(m)}$ since there are $O(\sqrt m)$ pools. This also works after exposing any whole global triples and their assigned boards, leaving uniform bijections on the unused sockets.

An unexposed row contributes $\sum_j P_j\prod Y_j$, bounded in modulus by $1+o(1)$ uniformly by Hölder. Indeed the shares sum to $1+O(1/l)$ and may be normalized to sum to one at uniform $o(1)$ cost by continuity, including at zero. An untouched board contributes
$$B_X=\sum_z B(z)\prod_i X_{i,z_i}$$
with $B$ from B129. The independent incidence signs give the sign average, even when signs on exposed edges are observed separately. By the norm certificate $|B_X|\le1$.

**Equality.** The only simultaneous board inputs with modulus one are all $q_i=P$ with constant phases on each port, or all $q_i=\delta_0$ with arbitrary phases. Indeed the strict witness comparisons in the interior of [B129](NORM.md#global-verification) give a strict inequality, the origin estimate has strict slack off the origin and the centered quadratic charges are strictly below cost unless all factors are constant. The intermediate exponents follow by Hölder on the geometric interpolation of the nonnegative normalized summands at fixed $q_i$, so equality requires equality at the constituent tests. At $P$, for each slot the checker finds four fixed other magnitudes permitting all three labels with positive $B$. Equality in the triangle inequality thus forces phase alignment. We may set every $\zeta_0=1$ without affecting moduli.

Consequently given any small neighborhood of the two local equality configurations, all other boards lose a uniform factor by compactness, including across the closed range of limiting shares. Since both global inputs are shared, all boards inside those neighborhoods have the **same** endpoint for sufficiently small neighborhoods.

## Sampling pairs of roots

Write $\pi_0$ for the law with zero board values and independent signs. Fix any test $1\le h\le H$ on an ordered pair of recorded stars and put $D=\max_{\nu=\pi_0,\pi}\mathbb E_{\nu\otimes\nu}h$. Sample $2k$ roots independently uniformly, paired in order, and require all their stars to be trees and mutually disjoint. With $k=\lfloor\alpha m\rfloor$, for any $\tau>0$ and sufficiently small fixed $\alpha>0$ we claim
$$
 \mathbb E_{\rm maps,roots}\sum_d
 K^{\otimes m}(d)L^{\otimes k_{\rm out}}(H_{\rm full}d)
 1_{\rm disjoint}\prod_{j=1}^k h_j
 \le e^{o(m)}(D+\tau)^k .
$$
Here $k_{\rm out}$ counts all rows. Expose these stars and apply the integral only to the rest. A touched board retains a sum over $d_b$ with weight $K(d_b)$ and for every unexposed port a factor
$\sum_j X_j\cos(2\pi j h_i(d_b)/7)$, where $h_i$ is its port form. Exposed rows retain the physical $L$ and the observed signs with their fair probabilities. This gives a bounded continuous contraction for each pair, with a common bound $C$.

At the $P$ endpoint every unexposed port inserts $L$. The four remaining ports on each leaf force its board to zero. The exposed rows then restore the center's two missing tests, forcing it to zero as well. The pair contraction has modulus $\mathbb E_{\pi_0^{\otimes2}}h$. At $\delta_0$ the remaining ports contribute $P_0^s$ each. The shares on each board total $\rho$, with one unit removed per exposed row across its incidences. Since $P_0=1/T$ and $\sum K=T^\rho$, this gives exactly $T^2$ per star against the independent board law, hence the other endpoint expectation. Continuity bounds a pair entirely inside the chosen neighborhoods by $D+\tau/2$.

For clarity, fix the integral variables **before** averaging exposures. The untouched-board tests still define a good or bad status for every board, using the unexposed input formula even on boards about to be touched. If at least $\delta m$ are bad, at least $(\delta-10\alpha)m$ remain bad. Their uniform loss absorbs $C^k$ for small $\alpha$. Otherwise, at each new pair the unconditional chance given previous exposures of hitting any bad board on a successful disjoint draw is $O(\delta/(1-10\alpha))$. The roots are uniform and each new neighbor is sampled from the remaining global sockets. Failed draws contribute zero, so no conditioning on future disjointness is needed. Choose $\delta$ small after the neighborhood, then $\alpha$ small after $\delta$. Iterated expectation gives the displayed bound. The integral measures are the same for every successful exposure, with only the polynomial correction factors depending on pool sizes.

## Separating the endpoints

For fixed high-girth maps and $d$, the unrestricted pair average is $\mathbb E_{M_d^{\otimes2}}h$. Excluding overlaps with earlier stars or within the new pair costs $O(H\alpha+H/m)$ per step by bounded degree. Thus whenever this average exceeds $D+3\tau$, the root expectation with disjointness is at least $(D+2\tau)^k$ for small $\alpha$. Positivity and the preceding bound give exponentially small expected weight on such differences intersected with the girth event.

Every probability $M$ different from both endpoints has $M^{\otimes2}$ outside the segment between their tensor squares. Taking marginals would force the same mixture for $M$, and the second moment of a distinguishing indicator rules out strict mixtures. Finite-dimensional separation, shifting the test to be at least one, and compactness therefore exclude the complement of any fixed neighborhoods of the endpoints with finitely many pair tests. Off zero, B131 distance excludes a sufficiently small neighborhood of $\pi_0$ by the frequency of nonzero centers. Markov and the B131 diagonal selection over increasing fixed girth and decreasing fixed tolerances give the claim. The exponent need not be uniform as the tolerance tends to zero.

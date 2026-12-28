# A smaller exponent would force the observed-exterior gap

The obstruction in [CLIQUE_COST](CLIQUE_COST.md) holds with the unit coefficient on $I(U;L\mid X)$ coming from the squared Bessel estimate. Here we test the assumption that this coefficient is optimal on physical exterior codes. All pivots are fixed. Let $W$ be the product report channel on $D$ ordinary sites, $\mu_D$ its reference law.

**Open sufficient condition.** Is there a single $1<c<2$ such that every independent $E\subset C_7^{\boxtimes D}$ and every nonnegative function $a$ on output strings satisfy
$$
 \sum_{e\in E}(Wa(e))^c\ \le\ T^D\mathbb E_{\mu_D}a^c,\qquad
 Wa(e)=\sum_y W(y\mid e)a(y)?
 \tag{1}
$$
At two this is the adjoint Bessel bound of [PIVOT](PIVOT.md). At one it fails on $E=\{1,6\}$ and the indicator of a report. Even $E=\{1,3,5\}$ and the indicator of silence require $2+(1-u)^c\le s$. A universal prefactor smaller than one is impossible because the all-zero singleton attains equality with the indicator of all reports. An affirmative answer for any one exponent below two proves $\inf_{m>0}g_+/m>0$. This would strengthen the pivot theorem and would still leave unrestricted capacity open.

## Equivalent channel inequality

For every joint law $Q$ on an exterior codeword $e$ and report $Y$, (1) is equivalent to
$$
 H_Q(e)+D(Q_Y\Vert\mu_D)\le D\log T+c\,\mathbb E_Q D(Q_{Y\mid e}\Vert W(\cdot\mid e)).
 \tag{2}
$$
Indeed in the variational formula for the output divergence use the test $c\log a$. Maximizing over each conditional law after subtracting the rightmost term gives $c\log Wa(e)$ by the finite Gibbs formula. Maximizing over the input with entropy added gives the log of the left side of (1). Take limits for zero test values. The test must allow correlated output functions, even when the channel factors.

## Why a gain in the coefficient suffices

Suppose otherwise that $g_+=o(m)$ along a sequence with $m\to\infty$ (one may take Cartesian powers). Use $J,U,F$ of [RESAMPLING](RESAMPLING.md) and $D=m+d-j$. Keep the outside positions including the other path sites as ordinary coordinates. Put
$$
 b_U=D\log T-\mathbb E D(W(\cdot\mid X_{J^c})\Vert\mu_D).
$$
Here $J^c$ includes the exterior. The entropy chain rule and the terminal divergence estimate give, on averaging over $J$,
$$
 H(X\mid U)-b_U
 =j\log T-g_+-\mathbb E D(P_{Z_J\mid U}\Vert\mu_j)
 =\mathbb E\sum_{i\in J}\log T_{F_i}+o(j).
$$
The notation suppresses conditioning on $J$. For a product clique label $L$ containing $X_J$, (2) applied given $L$ gives as in [ACTIVITY_FLAGS](ACTIVITY_FLAGS.md)
$$
 H(X\mid U)-b_U\le I(X;L\mid U)+(c-1)I(U;L\mid X).
$$
Indeed the outside words given a label are distinct and independent. The conditional channel cost is $I(U;L\mid X)$, and expansion of the output divergence on the left of (2) returns one copy of this cost.

Sample the edge labels independently given $X,U$ using $M$ at each tested letter and flag. Apply identity (2) of CLIQUE_COST with the full variables $X,U$ in place of $A,F$ and the comparison kernels evaluated on their local letters and flags. It uses only the entropy expansion. Inactive endpoints cost $o(j)$ extra because their overlaps are bounded below. Thus
$$
 \mathbb E D(P_{L\mid X}\Vert\bigotimes_{i\in J} v_{X_i}^2)
 +\mathbb E D(P_{L\mid U}\Vert\bigotimes_{i\in J} h_{F_i}^2)
 +(2-c) I(U;L\mid X)\le o(j).
 \tag{3}
$$
In particular the first two terms are sublinear unconditionally under the hypothetical escape, using the known $c=2$ case.

But the first term plus $I(U;L\mid X)$ equals
$$
 \mathbb E\sum_{i\in J}D(M(\cdot\mid X_i,F_i)\Vert v_{X_i}^2).
$$
This grows linearly. The mean frequency of letter 2 tends to $1/6$ by [marginal rigidity](RESAMPLING.md), and its limiting conditional flag probabilities are both positive. The two edge laws for letter 2 are distinct. Indeed the ratio $h_1(l)/h_0(l)$ differs on edges 12 and 23 since $\sqrt T h_1-\sqrt s h_0=v_0$ has first component $u$ and second component $-u^2/\sqrt{1-u^2}$ by pairing with $v_1,v_2$. Hence at least one divergence is strictly positive. This contradicts (3) for $c<2$.

Equivalently, failure of the gap would force near sharpness of (2) at two with a linear channel cost, already on the specific conditional exterior ensembles indexed by edge strings. A counterexample to the universal (1) need not simulate those ensembles. Preserve this distinction when testing candidates. No bound on the pentagon, W32.3 or the Haemers graph is assumed.

## One coordinate and conditional trees

For $c=7/4$, (1) holds for all one-coordinate independent sets. Write $x=a(0)$ and $y=a(1)$. The budget is $sx^c+y^c$. A set containing zero uses at most $2x^c+y^c$. Otherwise let $l$ count selected endpoints. If $l=0$ at most two interior letters occur. For $l=1,2$ the cost is at most
$$
 (3-l)x^c+l((1-u)x+uy)^c.
$$
Weighted Hölder proves the desired bound if
$$
 l\left[(1-u)^{7/3}(s-3+l)^{-4/3}+u^{7/3}\right]^{3/4}\le1.
$$
Both are strictly below one by [rational enclosures](checks/flags.py).

Consequently (1) holds at this exponent for codes whose letters available at each node of some fixed coordinate order form an independent set, conditional on the exact earlier letters. Apply induction to each suffix with input test averaged over the first report given the first letter. Then use the one-letter bound at each fixed suffix output. The output test can be fully correlated. This argument fails on general codes because confusable first letters can coexist when the suffix separates them. In particular no coordinate of the eight-word [G19 code](G19-REVIEW.md) has independent projection.

## Every square code

**Finite result.** At $c=7/4$ inequality (1) holds for every $D=2$ code and every nonnegative function on four outcomes. The [replay](checks/exponent.py) uses integer verification. This extends the conditional tree argument to nodes processing one or two letters at a time, when the projected block at that node is itself a code.

For a positive test vector $h$ define $b_y=T^D\mu_D(y)=s^{D-|y|}$. A sufficient certificate is
$$
 \sum_{e\in E} W(y\mid e)(Wh(e))^{3/4}\le b_y h_y^{3/4}\quad\text{for every }y.
 \tag{4}
$$
Indeed apply Jensen to $(Wa(e)/Wh(e))^{7/4}$ with probabilities proportional to $W(y\mid e)h_y$, multiply by $Wh(e)^{7/4}$ and sum. For any dimension this certificate is also necessary when (1) holds. On each connected component of outputs linked by a common positive row, maximize the ratio in (1) on the compact positive-orthant unit sphere including its boundary. An optimizer has no zero coordinate there, since adding mass at a zero next to a positive coordinate increases the numerator to first order with only higher-order denominator cost. Stationarity gives (4) with the right side scaled by the optimal ratio. Unused columns permit any positive entry.

The script enumerates maximal cliques in the graph of separated pairs by pivoting on a possible or excluded vertex. Each maximal extension must contain a possible nonneighbor of the pivot, counting the pivot itself if possible. The loop excludes each processed vertex from later branches. Nonmaximal subsets only decrease the left side. Collapse symbols to forced report, noisy report or silence. This gives 595 distinct vectors of nine multiplicities. Each hex digit is safe because at most four ordinary rows contribute to a type and at most three words lie in any row.

For each vector a numerical iteration proposes $h_y=t_y^4$ with positive integer $t_y$. Only (4) decides acceptance. With $B=10^9$, round the channel entries upward to $w_{ey}/B^2$ by upper bounds on both $u$ and $1-u$. Round budgets down to $q_y/B^2$. Compute $z_e$ by taking the integer fourth root rounded up of $B^2\sum_y w_{ey}t_y^4$. Then $z_e/B\ge (Wh(e))^{1/4}$ and it suffices to check $\sum_e w_{ey}z_e^3\le q_y t_y^3 B^3$. The script asserts this for all signatures and checks the rounding bounds with the cubic for $u$.

For larger codes the missing step is to choose compatible certificates for overlapping suffix projections when neither the first letter nor the first pair separates the branches. A separate maximizing vector for every slice cannot simply be substituted into the same sum.

## Consequence for any putative escape

The one- and two-letter result gives a structural condition without assuming (1) in general. For each $J,L$ cover the remaining outside code by subsets admitting the conditional tree proof above. Allow arbitrary randomized selection of a containing subset $B$ using $X,J,L$ only. Even the information needed to identify the subset **given the reports and the edge labels** must obey
$$
 I(X;B\mid U,L,J)\ge (\kappa/4-o(1))j,
\quad \kappa=\frac16\sum_{a=1}^6\sum_f P(f\mid a) D(M(\cdot\mid a,f)\Vert v_a^2)>0,
$$
where $P(f\mid a)$ is the reference flag kernel. In particular the maximum cover size over $J,L$ must grow exponentially in $j$.

Indeed use $(L,B)$ in the conditional channel argument with $c=7/4$. The extra first information cost is the left side above. The second cost does not increase because $B$ is sampled independently of $U$ given $X,J,L$. By (3) at two, the first divergence there is already $o(j)$. The averaged single-site divergence identity following (3), marginal rigidity and resampling therefore give $I(U;L\mid X,J)=(\kappa+o(1))j$. Substitution gives the result. The scale here is the selected terminal block, and the outside words include the other path sites.

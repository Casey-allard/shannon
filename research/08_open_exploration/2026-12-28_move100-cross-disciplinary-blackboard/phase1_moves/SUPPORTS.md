# Simultaneous separation patterns on prescribed blocks

Fix a positive integer $r$. Prescribe $r$ blocks for distance two and **two blocks for distance three**, all disjoint and each of size $k$. Independently at each marked site draw a uniform unordered chord $\{a,a+d\}$ of the indicated distance. Use this **same prescription for every word**. A partner of $x$ must belong to the code and every separation from $x$ must use the exact chord prescribed there. Write $S_B(x,y)$ for the separating sites in block $B$. Count ones anywhere.

**Theorem.** For heptagon codes $C$, $M=|C|$, $\Delta=n\log T-\log M=o(k)$, $k\to\infty$, there is $c_r>0$ such that except with probability $e^{-\Omega_r(k)}$ over the prescription and uniform word $x$, there are at least $e^{c_r k}$ partners with

* at least $c_r k$ ones and at least $c_r k$ separations **in every block in the same pair**,
* for **each block** $B$, any two selected partners have $S_B$ at symmetric difference distance at least $c_r k$.

Thus even one block distinguishes the selected partners after allowing small errors in their separation sets. Markov gives exponential exceptions first for prescriptions and then for words. One can trim longer blocks, or split a single three-block in two, before drawing. No simultaneity over adaptively chosen blocks is asserted.

[B53](../../2026-12-27_move97-localized-extraction/AVOIDANCE.md) prices avoidance with all chords allowed. [Move 99](../../2026-12-27_move99-configuration-entropy/RESPONSE.md) already mixes the two orbits without common endpoint prescriptions. [CHORD](CHORD.md) counts partners with opposite predictions, but one-step differences could account for the entire count. Here we drop the prediction constraint. We use **positive corrections on both endpoints**, a larger weight on twos and an average only for discarded pairs. The lower estimate is for each prescription separately.

## The local perturbation

Use $P=I+uA$ with $A$ cycle adjacency, $q=\cos(\pi/7)$, $u=1/(2q)$ and $T=7q/(1+q)$. In the notation of [signed components](../../2026-12-27_move99-configuration-entropy/BALANCE_COMPONENTS.md), $v_a$ have Gram $P$, handle $h$ and $d_{ab}$ is dual to $v_b$ among the four nonneighbors of $a$. Put $g_2=2q-1$, $g_3=2q(1-g_2)$. Then
$\langle h,d_{ab}\rangle=g_d/\sqrt T$ for a chord of length $d$, and $\|d_{ab}\|^2<10$.

Take $t>0$ sufficiently small depending only on $r$, $z_2=10t$, $z_3=t$, $\tau_d=7\sqrt T z_d/2$. Use **unnormalized** local vectors
$$
 v_a\otimes h+\tau_d d_{ab}\otimes v_a
$$
if $a$ is an endpoint with mate $b$, and just $v_a\otimes h$ otherwise. The whole-word Gram $K$ has nonnegative entries. A separation gives zero unless prescribed, in which case it gives $7z_d$. Adjacent entries stay positive by continuity. The local handle $h\otimes h$ gives a relative amplitude factor $1+7g_d z_d/2$ at each hit.

Put $H=20r g_2+4g_3$. For fixed $x$ the hit count per block has law $\mathrm{Bin}(k,2/7)$. The expected fraction of words with squared product handle overlap below $T^{-n}e^{(H-0.01)tk}$ is exponentially small. Indeed the expected relative log gain is $(Ht+O_r(t^2))k$ and the independent bounded contributions satisfy Hoeffding. Call the other words high. For any prescription and any set $U$ of high words, projecting the sum onto the handle gives
$$
 M^{-1}\sum_{x,y\in U} K(x,y)\ \ge\ (|U|/M)^2 e^{(H-0.01)tk-\Delta}. \tag{1}
$$

Write $B_d$ for distance-$d$ adjacency. Averaging **one** marked factor gives
$$
 R_d=P+z_d(a_d A+B_d)+b_d I,\qquad
 a_d=\cos(6\pi d/7)/q,\qquad 0\le b_d=O(z_d^2).
$$
The quadratic correction is diagonal, since the two endpoints are orthogonal. The linear term is circulant by rotation, with zero diagonal and distance-$d$ coefficient $z_d$. It vanishes in quadratic form on the null modes $\pm3$ of $P$, since it is the cross term with the original vector matrix. This determines the adjacent coefficient. In particular $0<a_2/u<1.25$, $-0.25<a_3<0$. By independence the full expectation is a tensor product.

## Bounds on discarded pairs

Let $\delta=0.001t$. Call pairs bad if they have fewer than $\delta k$ ones or fewer than $\delta k$ separations in at least one block. We claim
$$
 M^{-1}\mathbb E\sum_{x,y\in C:\ \mathrm{bad}} K(x,y)
 \le (r+3)e^{(H-0.02)tk}. \tag{2}
$$
For each event separately reduce the counted entries by a factor $\epsilon=1/1000$ before summing and restore at cost at most $1000^{\delta k}\le e^{0.007tk}$. Exterior factors are $P$ with this reduction only for the ones event.

First consider a block with too few separations. We increase reduced factors entrywise to nonnegative PSD matrices **before** taking tensor PSD comparisons. All final upper factors have support on the diagonal and adjacent letters, so their product restricts to a diagonal on $C$. List the first-order coefficients of the log diagonal per site in units of $t$, allowing $O(t^2)$ errors in the log.

* Full twos cost $20g_2$. Indeed $R_2\preceq(1+2g_2 z_2)P+b_2 I$ since $2g_2P-a_2 A-B_2$ has eigenvalues $4(1-v)(v+q)$ at $v=\cos(2\pi j/7)$, as in [HEAT](../../2026-12-27_move99-configuration-entropy/HEAT.md).
* Full threes cost $1.39$. We have $B_3\preceq1.39 I+0.31 A$ by evaluating the four frequencies. Thus use $P+(1.39z_3+b_3)I+(0.31+a_3)z_3 A$.
* In the reduced block take $\epsilon R_d+(1-\epsilon)F_d$, where $F_2=(1+1.25z_2)P+b_2I$ and $F_3=P+b_3I$. These mixtures dominate the reduced factors entrywise and are PSD. Apply the preceding full bounds to the $\epsilon$ term. Costs are at most $12.51$ for reduced twos and $0.00139$ for reduced threes.

For one reduced three-block the total coefficient is at most $20r g_2+1.39139$. For one reduced two-block it is at most $20(r-1)g_2+12.51+2.78$. Both are below $H-0.035$. The narrow margin comes from $4g_3>1.427$.

For too few ones, raise all reduced adjacent entries to $0.1$. These factors are diagonally dominant and split into nonnegative rank-one terms. Use [PATH](../../2026-12-27_move99-configuration-entropy/PATH.md) successively on the twos, with diagonal $1+b_2$, paying $1+b_2+\sqrt2 z_2$ per site. Its replacements also split into nonnegative rank-one terms for small $t$, so each step applies. On the threes pay only $1+b_3+z_3$. The [adjacent mass transfer](../../2026-12-27_move99-configuration-entropy/HEAT.md) gives $f^\top B_3 f\le f^\top(I+A)f$ for nonnegative $f$. Moving adjacent masses together in $I+A-B_3$ never needs to increase the form, since the split is affine. On independent support the distance-three graph is a matching because the two distance-three neighbors of any vertex are adjacent. Thus the final form is nonnegative. Replace $z_3B_3$ by $z_3(I+A)$ as in PATH, keeping the rank-one decompositions throughout. The final tensor is diagonal on the code, with exterior cost one. Now $10\sqrt2 r+2<H-0.035$ for every $r\ge1$. After restoration and the $O_r(t^2)$ errors, (2) follows for sufficiently small fixed $t$.

## From one partner to many patterns

Take a largest set avoiding all good prescribed pairs and let $U$ consist of its high words. All its nonzero Gram entries count in (2). Comparing with (1) gives
$\mathbb E(|U|/M)^2\le(r+3)e^{\Delta-0.01tk}$.
Adding the low words after Cauchy–Schwarz, the expected maximum avoiding fraction is exponentially small. In particular, so is the probability a random word has no good partner.

Now retain a uniform $m=\lfloor k/2\rfloor$ sites independently in each block, treating the other sites as exterior. Apply the last conclusion at size $m$ with the **same** $t$, since $\Delta=o(m)$. Conditional on the retained sets the chords there have the required law. Except with exponentially small probability over the original prescription and $x$, the probability over retention alone of finding a partner with at least $\delta m$ ones and $\delta m$ separations per retained block exceeds $1/2$.

For such a prescription and word take a maximal family of partners satisfying these count thresholds on the original blocks and with pairwise symmetric difference at least $\delta m/4$ **on every block**. Any partner surviving retention is within $\delta m/4$ on some block of some family member, including itself if selected. Thus at least three quarters of one fixed member's separating sites in that block were retained. For any fixed set of $s\ge\delta m$ sites this has probability at most $e^{-s/8}$ by the hypergeometric Hoeffding bound. A union bound gives at least $e^{\delta m/8}/(2(r+2))$ members. This proves the claim.

## Limits and controls

The proof uses two particular heptagon Fourier comparisons. The same expense for three full three-blocks with just one reduced would be $2(1.39)+0.00139>6g_3$. This failure of the estimate does not exclude partners on three such blocks. A different operator bound or an obstruction using the whole code is needed. Nor have we forced opposite predictions for this family.

For the pentagon there is only one separating orbit, and the two-block comparison of distinct orbits is unavailable. On repeated diagonal pairs a random prescribed chord at a designated site incident to the starting letter gives a flip with a one-step change at its mate. Independent flips in distinct factors give exponentially many patterns. The same control is available on products of the nonlinear keyed four-letter code by varying the second pair with the first pair fixed. These controls illustrate why pattern multiplicity by itself does not contradict equality. There is no new multiplicative functional, complement bound or change to the Haemers example. See [checks](../checks/supports.py).

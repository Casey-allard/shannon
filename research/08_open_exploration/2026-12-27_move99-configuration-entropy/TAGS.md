# Counting all partial assignments on the grids

This proves part 2 of the [grid theorem](GRIDS.md). B60 rules out inferring joint rigidity from isolated matching tests. The construction gives simultaneous maps to the label set for every mask, with collisions that are genuine forbidden pairs. The proof uses the multiplicity of a collision across maps. The [earlier counting argument](COUNTING.md) used a single physical kernel.

## A family of maps

Fix $J$ of size $r\le R$, take its good layer and let $I\subseteq J$ consist of the positions whose colors appear only once on $J$. Put $b_0=r-|I|\le\epsilon r$. In the selector space let $g_{ij}$ be the unit increment at the grid cell of $i$ in copy $j$ of this layer. For each vector of copy choices $\sigma\in[h]^I$ define a map from the $m2^r$ options (label, mask) to the $m$ labels by
$$
\phi_\sigma((x,s),a)=\left(x,\ s+\sum_{i\in I} a_i g_{i,\sigma_i}\right),
$$
where $x$ denotes the original message and $s$ the entire selector. Labels on the right exist since we include all selectors.

Two distinct options with the same image cannot occur in the same assignment. For distinct labels their messages coincide and the selector difference is $\sum_i (b_i-a_i)g_{i,\sigma_i}$ for masks $a,b$ in that order. The guards stay near. At each $i\in I$ the physical difference after masks is $2(b_i-a_i)+a_i-b_i=b_i-a_i$. Every other position of $J$ has unchanged selector contribution, since none has a chosen color. Outside $J$ each difference is at most one in magnitude. Options from the same label are mutually exclusive anyway.

Within each fiber of each map the masks are distinct by cancellation for fixed mask. For a fixed pair with masks differing in $k$ positions of $I$, the fraction of maps on which it collides is at most $h^{-k}$. Indeed, in each such color the selector difference specifies the copy uniquely if a collision is possible. The discarded positions may have different bits without affecting the map. We pay explicitly for them below.

## The counting lemma

Join options that collide in any map. It suffices to count independent choices of one option per label in the given subset $U$. Let $h$ be large, $\eta=h^{-1/4}$,
$$
k=\left\lceil \frac{8r}{\log h}\right\rceil,\qquad
V=2^{b_0}\sum_{0\le j<k}\binom rj .
$$
Take any remaining set of $S>(1+\eta)Vm$ options. In each map the number of ordered collisions including self-pairs is at least $S^2/m$ by Cauchy–Schwarz. At most $SV$ have fewer than $k$ differing bits in $I$, since the masks within a fiber are distinct. The remaining ordered pairs are counted on at most an $h^{-k}$ fraction of maps each. Hence the induced graph has average degree at least
$$
\eta V h^k\ \ge\ V h^{1/4}e^{4r}.
$$
The last step uses $k\ge\max(1,8r/\log h)\ge(1+8r/\log h)/2$.

Choose a maximum-degree pivot with deterministic ties until the threshold is reached. Delete an unselected pivot alone. For a selected pivot record it and delete its closed neighborhood. An independent assignment survives in the records and final remaining set. The unordered record determines the remaining set by replay. It contains at most $m z$ pivots, where
$$
z=\frac{2^r}{V h^{1/4}e^{4r}} .
$$
There are at most $\exp(mz\log(e2^r/z))$ such records by the binomial sum bound. Within the remaining set **plus the record**, at most $m((1+\eta)V+z)$ options are available. For nonempty $U$ of fraction $p_U$, the product of the per-label list lengths is at most their mean raised to $|U|$. Thus
$$
\frac1m\log F_J(U)
\le z\log(e2^r/z)+p_U\log\!\left(\frac{(1+\eta)V+z}{p_U}\right).
$$

For $p_U\le2^{-r}$ the elementary bound $p_U r\log2\le p_U\log(1/p_U)$ suffices. There are at most $2^r$ larger parts, even if they choose different blocks. The sum of their record costs is $o_h(1)$ uniformly in $r$, since $V\ge1$ and
$$
2^r z\log(e2^r/z)
\le h^{-1/4}(4/e^4)^r (1+\tfrac14\log h+4r).
$$
Here we used monotonicity in $z$ and substituted its upper bound with $V=1$. Also
$$
\frac{\log V}r\le \epsilon\log2+h_2(8/\log h)
$$
by the binomial bound for $8/\log h<1/2$. The ceiling in $k$ works even when $r$ is fixed, since $k-1<8r/\log h$. Summing proves the uniform partition estimate
$$
\boxed{\frac1m\sum_j\log F_{J_j}(U_j)
\le H(p)+r\big(\epsilon\log2+h_2(8/\log h)\big)+o_h(1).}
$$

The same argument proves the abstract [G06](G06.md) estimate without the $2^{b_0}$ cost. For one subset of fraction $p_U>2^{-r}$ divide the record cost by $p_U$ using $1/p_U<2^r$. For smaller subsets use the elementary bound.

## What this excludes and what survives

* **Every prescribed sublinear range.** Send the parameters through the stages of [the construction](GRIDS.md#choosing-the-colorings). Since $A>1$, the bound is stronger than the required $A H(p)+3\tau r$ for every fixed $\tau>0$ eventually, throughout the prescribed range. This includes arbitrary blocks of size 256, and parts chosen after inspecting the code.
* **Some positive linear range at fixed accuracy.** Fix small $\tau>0$. Under equality take one sufficiently large stage and then let $K$ grow. The deficit is at most $3\tau^2$, the guard fraction is below $\tau$ and the coefficient of $r$ beyond $H(p)$ is below $3\tau$. The range contains $r\le c(\tau)n$ for some $c(\tau)>0$. There is no reason here for $c(\tau)$ to be close to $\tau$.
* **A larger block exposes the construction.** Partition by the $K$ total row sums, one per color aggregated over all copies and layers. This costs at most $K\log7$ nats. Within a part, distinct selectors must be separated in the guards, since an allowed nonzero difference uses just one layer and has a nonzero sum in each changed color. For equal selectors, different messages differ in more than $2Kp$ blocks. Take $J$ to be any $2Kp$ entire data blocks, $r=2Kpd$. All binary masks on all retained labels are now free within each part. Thus the normalized log count is $r\log2$ while $H(p)/r\le\log7/(2pd)$. For fixed $0<3\tau<\log2$, large stages have $r/n<\tau$ and $A H(p)/r+3\tau<\log2$. These codes fail the full simultaneous test even if any $\le\tau n$ axes are reserved. Choose the $2Kp$ message blocks with the most unreserved data positions and use just those positions. Averaging leaves at least $(1-\tau n/N)2Kpd$ positions, and the same proof applies. In the diagonal sequence even this defeating block is sublinear. It is larger than the range prescribed before constructing that sequence.
* **The large end of the range is already controlled on the original sequence.** On any sequence with $\log m/n\to\log T$, each assignment on a part injects into a code of that size since the original boxes are disjoint. The [uniform counting estimate](SPLITTING.md#counting-at-a-prescribed-deficit) with $\lambda=2\log(1/\tau)$ yields
$$
\frac1m\sum_j\log F_{J_j}(U_j)
\le (A-1)H(p)+n\log(1+\tau^2)+o(n).
$$
Hence $r\ge \tau n/3$ cannot violate M99.10 there for fixed $\tau$, since $\log(1+\tau^2)<\tau^2$. This uses a vanishing deficit and need not hold on a downstream state with fixed positive deficit.

**Changed question.** Can the defeating block be selected *after seeing the code*, with its length free to range up to $\lceil\tau n\rceil$? The simultaneous criterion needs only one violation. A proof which first fixes a sublinear upper scale and uses the rate alone will encounter the construction. The example itself gives no obstruction to an argument using additional structure of exact optimizers or a multiscale choice on the given state. As in [B53](../2026-12-27_move97-localized-extraction/AVOIDANCE.md), taking an inexpensive class devoid of all mixed pairs is unavailable on exact optimizers. In a general code the selected class must allow coordinated assignments even in the presence of contacts.

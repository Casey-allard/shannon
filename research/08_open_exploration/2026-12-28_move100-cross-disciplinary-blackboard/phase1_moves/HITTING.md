# What a random mark detects

[Partial Prices](PARTIAL_PRICES.md) charged a single occupied site. A diffuse support can have small occupancy everywhere. Mark an arbitrary set $U$ and retain words with zero or one occupied mark. In the latter words move the unique marked letter to **one common new position** after removing $U$. Any original separation inside $U$ used the same position in both words, so the resulting code stays separated.

Write $Z=\sum_w c^{-d(w)}$, $\delta=1-Z$, and $\gamma=c/u\ge1$ as in Partial Prices. Let $M_j(U)$ be total weight hitting $U$ exactly $j$ times. Then for every $U$
$$
 M_0(U)+\gamma M_1(U)\le1. \tag{1}
$$

## Necessary spread of costs

Fix any set $S$ meeting every support. This can be the support of any single word in a nonempty separated family without the empty word. Write $h_w$ for its intersection size with the support of $w$. If $\gamma>1$ and $\beta=1/\gamma$, then for every $0<p\le1$
$$
 F(p)=1-\sum_w c^{-d(w)}(1-p)^{h_w}\ \ge p^\beta.
$$
Indeed include each site of $S$ independently in $U$ with probability $p$. Averaging (1) gives $\gamma pF'(p)\le F(p)$, so $F(p)/p^\beta$ decreases weakly to one at $p=1$.

Let $m=\min h_w$, $B=\sum_w c^{-d(w)} h_w$. Since $F(p)\le\delta+pB$, the bound can be strengthened by starting at $p_0=1/m$ where $F(p_0)\ge 1-e^{-1}=a$. Thus
$$
 \delta+p B\ge a(mp)^\beta\qquad (0<p\le1/m).
$$
In particular if $0<\delta<a/2$, take $mp=(2\delta/a)^{1/\beta}$ to get
$$
 B/m\ge (a/2)^\gamma\delta^{1-\gamma}.
$$
More locally, for $R\ge1$ and $z=(a/(2R))^{1/(1-\beta)}$, substitute $p=z/m$ and split at $h_w=Rm$ to obtain
$$
 \sum_{h_w>Rm}c^{-d(w)}\ge (a/2)z^\beta-\delta .
$$
These tests apply to **every** hitting set simultaneously. In particular, any sequence with $Z\to1$ and bounded mean-to-minimum intersection ratio for even one choice of hitting set per family forces $u=c$ and hence conversion. Taking all sites gives the word-length version. The ordinary root limit has no such total-weight guarantee.

## B171. Intersecting supports alone can pass all masks

Fix any $c>1$ and any finite $\gamma>1$. There exist families of **distinct** pairwise intersecting supports with weights exactly $c^{-|D|}$ and total weight tending to one satisfying (1) on every subset. Even their minimum pairwise intersection can tend to infinity. These are set systems. No separated heptagon labeling is claimed.

Choose $0<\lambda<1/\gamma$. Start with a random nonempty base set $B_0$ whose maximum site occupancy is $\epsilon$. Take the union $D$ of $N$ independent copies, where $N$ has generating function $1-(1-z)^\lambda$ (the [Sibuya law](https://search.r-project.org/CRAN/refmans/copula/help/rSibuya.html)). Its coefficients are positive by the binomial series and sum to one by increasing $z$ to one. For a mask $U$ let $p$ be its base hit probability and $p_i$ the base probability of hitting precisely $\{i\}$ in $U$. Then
$$
 \Pr(D\cap U\ne\varnothing)=p^\lambda,\qquad
 \Pr(|D\cap U|=1)=\sum_{i\in U}\big[p^\lambda-(p-p_i)^\lambda\big].
$$
The second formula follows by subtracting avoidance of $U$ from avoidance of $U\setminus\{i\}$. If $p\ge\sqrt\epsilon$, the sum is at most $\lambda(1-\sqrt\epsilon)^{\lambda-1}p^\lambda$ by the derivative bound, since $p_i\le\epsilon$ and $\sum p_i\le p$. Hence the expected mask score (one for no hit, $\gamma$ for a single hit, zero otherwise) is at most one for small $\epsilon$. For $p<\sqrt\epsilon$ it is at most $1+\gamma\epsilon^{\lambda/2}$.

### Distinct supports with prescribed weights

Take $q$ vertices and replace each edge of the complete graph by $q$ sites. A base set consists of the entire star of a uniform vertex and an independent uniform choice of $q^2$ extra sites from a separate pool of $q^8$. Thus $\epsilon=2/q$ for large $q$ and any two base sets meet in at least $q$ sites. Keep only outcomes $N\le\lfloor\sqrt{\log q}\rfloor$ as a subprobability law $\mu$. Its mass tends to one, its scores only decrease, and all remaining sizes are between $q^2$ and $2q^2\sqrt{\log q}$. Each atom has mass at most
$$
 \binom{\lfloor2q^2\sqrt{\log q}\rfloor}{q^2}/\binom{q^8}{q^2}
$$
since even the first extra set must lie inside the prescribed union. This is at most $(2\sqrt{\log q}/q^6)^{q^2}$ and therefore below $c^{-|D|}$ for large $q$.

Scale $\mu$ by $(1-2/q)/(1+\gamma\epsilon^{\lambda/2})$ to obtain $\nu$. Include each possible support independently with probability $\nu(D)c^{|D|}$. Each expected weighted score is now at most $1-2/q$. Each summand is bounded by $b=\gamma c^{-q^2}$, and total variance is at most $b$ since the mean sum is at most one. Bernstein's inequality bounds the probability of absolute deviation above $1/q$ by $2\exp(-1/(3q^2 b))$ for large $q$. This beats the union bound over $2^{q^8+q\binom q2}$ masks. The empty mask also checks the total weight. This proves the assertion.

The construction explains why the missing information is about the actual separations. For instance two stars with different centers must separate on their common edge sites or the extra sites. The mask scores never check the compatibility of such decisions. At $\gamma=1$ the spread argument has no force, as required on the pentagon. No spectral values for the calibration graphs are inferred from the artificial supports.

## Actual letters exclude almost all of this example

For $3\le c\le7/2$ we can require that **every subfamily** admitting a separated heptagon labeling has weight at most $\exp(-\Omega(q^2))$. The reviewer and Codex independently found the pinning argument for a single star. We apply it to all layers.

Before scaling the subprobability also discard outcomes in which two independent extra sets meet. The discarded mass is $O((\log q)q^{-4})$ by expected intersection and a union bound. This only decreases every unscaled score. Group the remaining supports by their star union and number $j$ of base draws, now determined by the size of the extra union. Write $s$ for the size of that fixed star union, $k=jq^2$ and $D=s+k$ for the common cost. Then $s\le k$ and there are $\exp(o(q^2))$ groups, even counting all ordered center sequences.

For each group put $t=\lfloor0.215D/\log q\rfloor$. Conditional on that group the extra union is a uniform $k$-set by permutation symmetry. In independent rounding the expected number of included supports in that group containing any specified $t$ extra sites is at most
$$
 c^D(k/q^8)^t\le\exp((\log(7/2)-1.29+o(1))D).
$$
The exponent is strictly negative. The probability of count at least $q^2$ is at most the mean to the power $q^2$ divided by $(q^2)!$, by counting subsets of successes. Thus with probability tending to one all counts are at most $q^2$, even after a union over the groups and choices of $t$ sites (at most $\exp(O(q^2\sqrt{\log q}))$). Choose a rounding satisfying both these and the mask conditions.

For any separated subfamily of size $M$ within a group, restrict the common star positions to a translated product of adjacent pairs, retaining at least $M(2/7)^s$ words. These must separate using extras alone. Pin one extra position and its value at a time. Among the current words take a reference word. Every other word must meet the reference on some remaining extra site to separate, and the reference itself still has a remaining site. Some site and value therefore retain at least a $1/(7k)$ fraction. Repeat $t$ times. The survivors share $t$ extra sites, so
$$
 M\le q^2 (7/2)^s (7k)^t
 \le\exp\big((\tfrac12\log(7/2)+0.43+o(1))D\big).
$$
Since $\tfrac12\log(7/2)+0.43<\log 3$, multiplying by $c^{-D}$ and summing over groups proves the claim.

This is a hereditary test on supports with a common core and sparse extra incidences. It makes no independence assumption on the chosen letters and uses actual pairwise separation. The unrestricted score construction works for the pentagon too. No conclusion about the value of $u$ follows from the countermodel.

## Keeping multiple hits by diagonal folding

B171 discarded every word with two or more hits. Instead independently rotate the letter alphabet at each marked site. Retain a word if its occupied marked letters now all agree, replacing them by a single copy on a common column (blank for no hits). A separation inside the mask persists under the common rotation of its witnessing site and hence after folding. A word with $j>0$ hits survives with probability $7^{1-j}$, saving $j-1$ occupied letters. Apply Partial Prices and average. With $\sigma=c/7$ this gives
$$
 M_0(U)+\gamma\sum_{j\ge1}\sigma^{j-1}M_j(U)\le1. \tag{2}
$$
The inequality holds for every mask. In particular (1) alone cannot account for the positive contribution from all multiple hits.

For the same random subset of a hitting set as before, put $r=1-\sigma$ and $v=1-\sigma/\gamma$. Averaging (2) gives
$$
 1-F(p)+(\gamma/\sigma)(F(p)-F(rp))\le1,\qquad F(rp)\ge v F(p).
$$
When $\gamma>1$ the resulting exponent
$$
 \theta_0=\frac{\log v}{\log r}<1/\gamma
$$
is strictly smaller by strict concavity of log applied to $v=(1-1/\gamma)+r/\gamma$. For $p\le1/m$, choose $n\ge0$ so $r^{n+1}/m<p\le r^n/m$. Then
$$
 F(p)\ge F(r^{n+1}/m)\ge a v^{n+1}\ge a v(mp)^{\theta_0}.
$$
Thus both spread estimates above hold with $(a,\beta)$ replaced by $(av,\theta_0)$. In particular the exponent of $1/\delta$ in the mean-to-minimum bound increases from $\gamma-1$ to $1/\theta_0-1$.

### The same obstruction survives

Choose $0<\lambda<\theta_0$ in the Sibuya construction. For fixed $U$ let $V$ be its independent thinning at retention $r$, and let $Z(V)$ be the base probability of hitting $V$, so $\mathbb E Z\ge rp$ where $p$ is the base probability of hitting $U$. We have $\operatorname{Var} Z\le\epsilon$. Indeed the variance is bounded by the sum of expected conditional variances over single bits given all others (expand in the orthogonal products of centered normalized bits). For bit $i$ its conditional variance is $r(1-r)$ times the squared hit increment, and the increment is at most $\epsilon$. Summing gives at most $\epsilon$ times the expected sum of decrements for deleting present bits. That sum counts the base probability of a unique hit, at most one.

Consequently $\mathbb E Z^\lambda\ge (rp)^\lambda-\epsilon^{\lambda/2}$ by the Hölder continuity of the power and Jensen. For the random union $D$, the score in (2) has expectation
$$
 1-p^\lambda+(\gamma/\sigma)(p^\lambda-\mathbb E Z^\lambda)
 \le 1+(\gamma/\sigma)\epsilon^{\lambda/2},
$$
since $r^\lambda>v$. The difference of hit probabilities counts a nonempty intersection with $U$ entirely missed by $V$. Use this new error allowance in the scaling before rounding. All scores remain in $[0,\gamma]$, so the same simultaneous concentration, truncation and pinning proofs apply. Thus even (2) on every mask can coexist with exponentially little labelable weight. The improved exponent is a necessary condition on actual families, not an ordinary rate estimate.

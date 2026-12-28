# The finite observer problem with two fixed positions

[Gemini G09](G09.md) at `76cb2f00f` supplied the constructions, projection inequalities and the bound $25\le f(5,3)\le26$. Codex verified the lower witness, excluded 26 by a finite compatibility check and strengthened the asymptotic upper estimate below. The count concerns [M99.27](OBSERVER.md) without a required owner.

Write $f(n,k)$ for the maximum number of sign vectors with at least $k$ free positions. Set $r=n-k$. We may enlarge every fixed set $G_x$ to size $r$, because the condition is disagreement somewhere on $G_x\cup G_y$ for each pair. Gemini's caution about physical realizability needs a correction. The four-letter table in M99.27 realizes every such array as independent physical labels. This gives no control on the rate or the simultaneous contact counts needed in [M99.29](CLIQUES.md).

## General checked bounds from G09

The binomial tail $T(n,k)=\sum_{j=k}^n\binom nj$ is too small for every $0<k<n$. Prefix one family by a fixed plus and the other by a free minus to obtain
$$
 f(n,k)\ge f(n-1,k)+f(n-1,k-1).
$$
For $k\ge n/2$ this gives $f(n,k)\ge 2T(n,k)-\binom nk$ by Pascal induction with boundaries $k=n$ and $2k=n$ (full cube by M99.27). For smaller $k$ use the full cube directly.

There is also a construction with $2\sum_{j\le r,\ j\equiv r\bmod2}\binom nj-\mathbf1_{2\mid r}$ vectors. For each such fixed set take both starting signs, flipping the current sign at each fixed position **before** recording that position. Use only one start for the empty set. For different fixed sets the relative sign flips at the first and second positions of their symmetric difference. At one of those two positions they disagree. Identical nonempty sets with opposite starts always disagree. In particular $f(n,n-1)=2n$ since each fixed singleton allows at most two vectors.

Let $d(A)$ count the labels with fixed set $A$ after enlargement. For every $m$-set $T$ with $m\ge r$,
$$
 \sum_{A\subseteq T} d(A)\le 2^m
$$
by distinct projections. Restricting the same arrays to these labels and axes and averaging also shows $f(n,n-r)/\binom nr$ is nonincreasing for fixed $r$ as $n$ grows.

For $r\ge2$, $n\ge3r-1$, the normalized count is at most
$$
 \frac{4^r}{\binom{2r}r}-\frac{r!r!(r-1)!}{(3r-1)!}.
$$
Indeed take $m=2r-1$. In any $(3r-1)$-set, equality for every $T$ would force each multiplicity to be the first term. Subtract that constant to get a function on $r$-sets whose sum over sets disjoint from any given $r$-set vanishes. This remains true for any smaller given set by summing over its $r$-supersets, since each disjoint term occurs equally often. Inclusion-exclusion then makes the sum over sets containing any given $r$-set zero, so the function vanishes. But the first term is nonintegral. The exponent of two in $\binom{2r}r$ is the binary digit sum of $r$ by summing the floors in the factorial valuations. Hence its power-of-two part is at most $2^r$, strictly below $\binom{2r}r=\prod_{j=1}^r(1+r/j)$ for $r\ge2$. Each $(3r-1)$-set therefore incurs total integer slack at least one. Averaging its $m$-sets and dividing by $\binom mr$ gives the displayed deficit.

## Exact result for five axes

For $r=2$ regard $d(ij)$ as edge weights and write $c(ij)=d(ij)-2$. Each $c$ is at most two and the sum around each triangle is at most two. A weight two in $c$ permits deletion of its endpoints at total cost at most two since their two weights to every other vertex sum to at most zero. On five vertices this gives $\sum c\le4$ if such an edge exists.

Otherwise the graph of positive edges is triangle-free and each positive weight is one. For a maximum-degree vertex let $B$ be its neighbors and $A$ the other vertices including itself. Then $B$ is independent and the degree sum over $A$ is at most $|A||B|$. So there are at most six positive edges on five vertices. Equality $\sum c=6$ forces no negatives, no internal edges in $A$ and every cross edge present, a $K_{2,3}$. Thus to reach 26 we must have $d=3$ across this split and $d=2$ within each part.

**Compatibility test by Codex.** Keep the two left axes and any two of the three right axes. The labels fixed inside these four axes give $4\cdot3+2\cdot2=16$ distinct projections. Every sign vector of the four-cube therefore has exactly one fixed pair assigned. Adjacent signs must have at least one endpoint fixing their differing axis. There are 32 edges and $16\cdot2=32$ incidences, so exactly one endpoint fixes it.

[The verifier](checks/observer.py) uses the low two bits for the left axes. It assigns each of 16 sign vectors in integer order one of six pairs, respecting the prescribed counts, the adjacent-edge rule and the union-of-fixed-sets condition against every earlier vector. These necessary tests retain exactly **352** arrays. For each array record two states, keeping the left axes and just one of the right axes each time. Restrict to labels fixed within those three axes and record their projected signs and fixed sets in sorted order. These states have eight entries. Across all arrays there are **112** states and 352 ordered pairs of compatible states.

In a five-axis solution each right axis has one such state independent of which other right axis was used in the intermediate projection. All three pairs of states must be compatible. The exhaustive check finds **no** $a,b,c$ with $(a,b),(b,c),(a,c)$ present, allowing repeated states. This excludes 26. The same verifier checks every pair of the 25 cyclic images from Gemini's five seeds. Hence
$$
 \boxed{f(5,3)=25.}
$$

## Consequence in larger dimensions

The forbidden five-axis pattern gives the following improvement over G09's $5/2$:
$$
 2\le\lim_{n\to\infty}\frac{f(n,n-2)}{\binom n2}\le\frac{32}{13}.
$$
The lower bound is the alternating construction. Repeatedly remove endpoints of weight two in $c$, at total cost at most $n$. On the remaining $m$ vertices the positive graph is triangle-free. If $m$ stays bounded the removed cost already suffices.

Suppose the remaining weight sum exceeds $3m^2/13$. Let $e$ be the positive edge count divided by $m^2$ and $\nu$ the total absolute negative weight divided by $m^2$. Thus $e-\nu>3/13$. Use the maximum-degree split above and write $a=|A|/m$, $b=|B|/m$. The number of missing cross edges divided by $m^2$ is at most $2(ab-e)$, because the degree sum over $A$ counts each internal edge twice. Also $ab\ge e>3/13$, $b\ge2e>6/13$ and $a>0.36$.

Choose two vertices of $A$ and three of $B$ uniformly without replacement within each part. By a union bound the probability of any missing positive cross edge is at most
$$
 \frac{12(ab-e)}{ab}\le52(1/4-e).
$$
The probability of a negative edge inside the chosen parts is at most
$$
 \nu m^2\left(\frac1{\binom{|A|}2}+\frac3{\binom{|B|}2}\right)\le52\nu
$$
for all sufficiently large $m$, since $2/(0.36)^2+6/(6/13)^2<52$. These bounds sum to strictly less than one. With all cross edges positive, no within-part edge can be positive by triangle-freeness. Thus some five vertices have exactly the forbidden pattern. Restricting to labels fixed on them contradicts the compatibility test. This proves the stated limiting bound after restoring deleted vertices.

The improvement concerns only a local multiplicity problem with two fixed positions. It does not change the exponential rate in M99.27 or either global capacity bound. No claim of literature priority is made.

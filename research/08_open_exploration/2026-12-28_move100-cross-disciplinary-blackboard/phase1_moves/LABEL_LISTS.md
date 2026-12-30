# Complete sections of random linear maps

[Arbitrary hits](ARBITRARY_HITS.md) gets representatives for a fraction
of the cells of an arbitrary balanced partition. [Systematic](SYSTEMATIC.md)
adds coordinates to label translates. Here use a random linear partition
of physical space and get every label at the original length. In contrast
to B51 the lists below must work under every simultaneous selection.
For related hashing results see [Dhar and Dvir](https://arxiv.org/abs/2204.01665).
We give elementary proofs over seven.

## Upper bound from failure probability

Write $A_n=\alpha(C_7^{\boxtimes n})$. Draw a uniform surjection
$H:\mathbb F_7^n\to\mathbb F_7^t$ among linear maps. With $S=7^t$,
let p be the probability there is no separated section, i.e. no
separated family $x_u$ with $Hx_u=u$ for every u. For $0\le s\le n-t$,
$$
 \boxed{p A_n\le 7^{s+t/2^s} S.} \tag{1}
$$

Fix a maximum code before drawing maps. First hash onto $k=t+s$
coordinates. The expected variance of bucket sizes about
$\mu=A_n/7^k$, averaged over buckets, is at most $\mu$.
Indeed two distinct words collide with probability
$(7^{n-k}-1)/(7^n-1)\le7^{-k}$. Expand the squares. In particular
the expected fraction $\delta_0$ of empty buckets is at most $1/\mu$.

Quotient the range by a uniformly random line s times in succession.
Given the current fraction $\delta_i$ of holes,
$\mathbb E[\delta_{i+1}\mid\text{current map}]\le\delta_i^2$.
A uniformly sampled affine line must be entirely missing to give
a new hole. Two different points drawn uniformly on it form a
uniform ordered pair of distinct points, so even their joint absence
has probability at most $\delta_i^2$. Concavity gives
$$
 \mathbb E[\delta_{i+1}^{1/2^{i+1}}\mid\text{current map}]
 \le\delta_i^{1/2^i}.
$$
The final map has uniform kernel by symmetry and we can randomize
the output basis. On failure even the fixed code misses a label, so
$\delta_s\ge 1/S$. Iterating proves (1).

Take $s=\lceil\log_2 n\rceil$. Then $7^{s+t/2^s}\le49n^{\log_2 7}$
when $t+s\le n$. If $m_n$ is the largest rank with success probability
at least half, for all sufficiently large n,
$$
 7^{m_n}\le A_n\le686 n^{\log_2 7}7^{m_n}.
$$
Use one success at $m_n$ and (1) at $m_n+1$, which has enough
spare coordinates by Lovász. Thus $7^{m_n/n}\to\Theta(C_7)$.
More generally with $7^{t/n}\to R$, if $p^{1/n}\ge\gamma-o(1)$
on any unbounded sequence for $\gamma>0$, then
$\Theta(C_7)\le R/\gamma$ since the roots of $A_n$ converge.
To improve Lovász it suffices that $\gamma>R/T$. One exceptional
map gives no such estimate.

## All constraints as forbidden translations

Put $J=\{0,1,-1\}^n$, $K=\ker H$ and choose a linear right inverse B.
For $3<R<\Theta(C_7)$ and $7^{t/n}\to R$ a typical map has all
the following properties.

1. $K\cap J=\{0\}$ by the union bound $(3^n-1)/S$. Thus every
   subset inside a single fiber is separated.
2. For fixed positive integer r with $3^{r+1}<R^r$, every fiber contains
   at most $7^{r-1}$ points of J, except with probability at most
   $3^{n(r+1)}/S^r$. More points give an affinely independent
   $(r+1)$-tuple. Its r independent differences are all killed with
   probability at most $S^{-r}$ by sampling a uniform kernel.
   The expected fraction of ternary vectors with a second ternary
   vector in their bucket is at most $(3^n-1)/S$.
3. A separated section exists by (1). The section and K are both
   separated and tile the whole space by unique addition. Subtract
   the representative of each word's label. Translating one section
   by all of K gives a proper coloring with exactly $7^{n-t}$ colors.

For $a\ne0$ define
$$
 E_a=\{z-Ba:z\in J,\ Hz=a\}\subset K.
$$
Lists $U_u\subseteq K$ give a separated union of $Bu+U_u$ exactly when
$$
 (U_u+e)\cap U_{u+a}=\varnothing
 \qquad (u,\ a\ne0,\ e\in E_a). \tag{2}
$$
This uses property 1. Each shift is a perfect matching between two
fibers. Their combined degree is $3^n-1$. Retain all shifts, including
collisions. No endpoint exclusion follows just by composing edge
exclusions along a walk. The bad event in (1) concerns sections
even when property 1 fails. For singleton lists (2) remains exact
without that property.

## Simultaneous list sizes within square-root error

For a fixed set of M words with $7^t\le M\le T^n$, let $N_u$ count
words with label u and set $\mu=M/7^t$. With $h=\lceil\sqrt n\rceil$,
for all sufficiently large n and a uniform surjection,
$$
 \Pr\{\max_u |N_u-\mu|>2\cdot7^{8h}\sqrt\mu\}
 \le 7^{-n}+n(7^{-h}+2\cdot7^{-2n}). \tag{3}
$$
The input set is fixed independently of H.

Use steps of $s=6h$ ranks. Start at the first $k=t+js$ with
$k\ge\log_7 M+2h$, which is below n eventually. Write
$\mu_i=M/7^i$ and $D_i$ for maximum absolute error divided by
$\sqrt{\mu_i}$ at rank i. The chance of a bucket of size greater
than $7^h$ at k is at most $M^{h+1}7^{-kh}\le7^{-n}$ by the
affinely independent tuple argument. Since $\mu_k>7^{-8h}$,
otherwise $D_k\le7^{5h}$.

At each step quotient by a fresh random s-space. Each fine map is
marginally uniform. By the preceding variance estimate and Markov,
outside an event of probability at most $7^{-h}$ the empirical
variance is at most $7^h\mu_i$. Mark a fine label bad if its absolute
error exceeds $7^{5h}\sqrt{\mu_i}$. Their fraction is at most
$7^{-9h}$. Given such a fine map, apply a uniform invertible change
of basis and drop s coordinates. There are at most $7^{i+sh}$
ordered affine h-frames in standard fibers (choose a base point
and h differences). Under the inverse basis change each is uniform
among independent affine frames **if we include a random translation**
before dropping coordinates. This translation just permutes the
coarse cells and can be undone. The probability all its points are
bad is at most $2(7^{-9h})^{h+1}$ by comparison with independent
sampling conditioned on affine independence. That event has
probability at least $1-\sum_{j=0}^{h-1}7^{j-i}>1/2$ since $i\ge6h$.
Thus with conditional failure probability at most $2\cdot7^{-2n}$
no coarse fiber has more than $7^h$ bad points. Summing good and
bad errors within each fiber gives
$$
 D_{i-s}\le 7^{s/2}7^{5h}+7^{h-s/2}D_i
          =7^{8h}+7^{-2h}D_i.
$$
Induction and the union bound give (3).

For $3<R<\Theta(C_7)$ apply (3) to one fixed maximum code. With
probability tending to one, the largest common list size m satisfying
(2) lies between $\mu-2\cdot7^{8h}\sqrt\mu$ and $\mu$ with
$\mu=A_n/S$. Retain all words up to the smallest bucket size.
For the upper bound count the union. All $m^S$ selections from
these lists work. A count of unrelated sections would not imply this.

## Packets with no internal separation test

Take $t=\lfloor4n/7\rfloor$, $R=7^{4/7}$, $b=1.071$,
$q=7^{\lfloor n\log_7 b\rfloor}$ and $d=\lfloor3n/200\rfloor$.
Then $3<R$ and $Rb<3.257<\Theta(C_7)$. Use $r=83$ above.
In any fixed basis of the $(n-t)$-dimensional kernel, use the
[packet conditions](DIVISIBLE_PACKETS.md) with degree d and size q.
The allowance there is at most
$$
 B_* = 7(1+z+\cdots+z^6)^{n-t}z^{-d},\qquad z=0.035 .
$$
It is exponentially smaller than q since
$(1+z+\cdots+z^6)^{600}<b^{1400}z^{21}$.
The condition $6\lfloor n\log_7 b\rfloor\ge d+1$ holds eventually.
Every packet also has the physical divisibility property since
a physical character restricts to a kernel character times a root
of unity.

Let L be the largest common number of disjoint packets per label
obeying (2) on their unions, on the event that K is separated.
Apply the counting theorem greedily within each bucket and trim
to a common count. With probability tending to one,
$$
 \mu-2\cdot7^{8h}\sqrt\mu-q-B_* \ \le\ qL\ \le\ \mu .
$$
Thus $(SqL)/A_n\to1$ in probability and
$L^{1/n}\to\Theta(C_7)/(Rb)$ in probability. The earlier slope
0.736 is not claimed here since each packet must stay in its fiber.

Any lists satisfying (2) with separated kernel give a code at the
exact product size. A typical upper bound below $T/(Rb)$ in
packet-count rate would improve the unrestricted upper bound.
Neither the random partition nor the list bound for J gives
that estimate.

[Integer constants and two-site replay](../checks/label_lists.py) ·
[Review](../G263.md)

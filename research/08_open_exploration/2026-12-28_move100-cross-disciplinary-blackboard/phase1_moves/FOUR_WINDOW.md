# Cuts that defeat additive preselection but permit direct insertion

Use [Additive cuts](ADDITIVE_CUT.md) with
$h(X)=\max\{K(X)^{-1/2},\lambda(X)^2\}$,
$K(X)=|N(X)+X-X|/|N(X)|$,
$N(X)=X+\{-1,0,1\}^n$ and
$\lambda(X)^2=\max_F|X\cap F|^2/(|X||F|)$ over affine flats.
[Shift guards](SHIFT_GUARDS.md) asks for a subcode X of A retaining
at least fraction $v^\epsilon$ with $h(X)\ge v^\epsilon$, where
$v=|N(A)|/7^n$. We disprove this. Unlike B54 we can work inside
**every exact maximum**, with an explicit range of exponents.
The same cuts admit a power gain by a direct construction.

## All proposed exponents for unrestricted codes

Take $A=\{0,2\}^k\times C_m$ for a maximum m-letter body of
size $M_m$. Then $v=(5/7)^k$. For any nonempty $X\subseteq A$
of fraction p,
$$
 \lambda(X)^2\le 2^{-k}/p,\qquad K(X)\ge p^2(6/5)^k.
$$
The first follows by inclusion and multiplicativity since the binary
factor has squared score $1/2$.

Draw two independent uniform words of A. Shift their sum by ternary
noise chosen as follows. On each header, sums 0, 2, 4 give a uniform
symbol in $\{6,0\},\{1,2,3\},\{4,5\}$ respectively. Each symbol
has probability at most $1/6$. On the body couple the first word
to a uniform ambient word within its neighborhood, then add the
second body. This gives a uniform output independent of the header.
The coupling exists by Hall. For each body subset S, inserting S
beside the part of a uniformly translated maximum code outside N(S)
gives $|S|/M_m\le|N(S)|/7^m$. Replicate each input $7^m$ times
and each output $M_m$ times, then match. This also covers $m=0$.

Condition on both words belonging to X, an event of probability
$p^2$. No output atom exceeds $6^{-k}7^{-m}/p^2$. Subtract a fixed
word of X to put the support in $N(X)+X-X$. Since
$|N(X)|\le5^k7^m$, the second bound follows.
Thus $p\ge v^\epsilon$ forces $h(X)<v^\epsilon$ whenever
$0<\epsilon<\log(6/5)/(4\log(7/5))$. This includes every
$\epsilon<c/2$ of Additive cuts since $c\le(\log_7 3)/4$.
Taking $k\to\infty$, $k=o(m)$ preserves the limiting optimal rate.
The neighborhood still holds $3^k M_m$ separated words by the
triple $\{-1,1,3\}$ in each header position.

## Exact maxima at arbitrary lengths

Fix $1\le k\le n$ coordinates in **any** maximum C of size $M_n$.
Restrict each to a cyclic interval of four symbols, choosing the
intervals by averaging to retain a cut A with
$$
 |A|\ge(4/7)^k M_n\ge(12/7)^k M_{n-k},\qquad
 (4/7)^k\le v\le(6/7)^k .
$$
The size comparison uses a product of triples and the lower volume
bound follows by the same translate argument. For
$0<\epsilon\le1/100$, every X retaining at least $v^\epsilon$
has $h(X)<v^\epsilon$.

Indeed put $L=(12/7)(4/7)^{1/100}$, so $|X|\ge L^k M_{n-k}$.
For a flat F whose projection on the k positions has dimension r,
select r independent coordinates on the projection. There are at
most $4^r$ projected points of X in it, out of $7^r$ possible
points of the flat projection, with equally sized fibers of F.
Each fiber of X has size at most $M_{n-k}$. Hence its squared
intersection score is at most
$$
 \min((4/7)^r,4^r/L^k)< (4/7)^{k/100}
$$
by splitting at $r=k/4$.

For the growth estimate the header projection P of X has at least
$L^k$ members. It shatters more than $k/10$ coordinates in the
sense of Natarajan. That is, on these coordinates it contains the
product of some two choices per position after projection.
Here is the [multiclass Sauer argument](https://paperzz.com/doc/6982876/a-generalization-of-sauer-s-lemma).
If the largest such dimension is d then
$|P|\le\sum_{i=0}^d\binom ki6^i$. Project away the last coordinate.
Count each prefix once, then bound its remaining multiplicity by
the number of pairs of its extensions. For each of the six pairs,
the prefixes with both extensions have dimension at most $d-1$.
Induction gives the claim with the empty family at dimension −1.
At $d\le k/10$ use the binomial expansion with weight $1/54$ to
bound the sum by $[(10/9)54^{1/10}]^k<L^k$.

In each shattered position let t be the nonzero difference of its
two choices. Every vector of displacements $0,\pm t$ on the d
positions lifts to a difference of two actual words of X. Each
header coordinate of $N(X)$ lies in a six-symbol interval. There is
a coupling sending uniform mass on these six symbols to uniform
mass on seven by displacements $0,\pm t$. Indeed a nonempty subset
of j allowed inputs reaches at least $j+1\ge7j/6$ symbols, since
translation by t generates the cycle. Apply Hall with replication.

Use the product transition on the d positions. For each displacement
choose one fixed full lift as above and add it to the entire input
word. On any fixed projected input and output pair the remaining
coordinates are translated injectively. Starting with counting mass
on $N(X)$, each full output receives mass at most $(6/7)^d$ by the
column sums. Thus $K(X)\ge(7/6)^d$ and
$K(X)^{-1/2}\le(6/7)^{k/20}<(4/7)^{k/100}$. This completes the
refutation for exact maxima.

## Direct expansion for the same cuts

Rotate each four-symbol interval to $0,1,2,3$. Replace each header
symbol by all choices in the indicated entry of one row.

| map | 0 | 1 | 2 | 3 |
|---|---|---|---|---|
| forward | −1,1 | 0,2 | 3 | 4 |
| reflected | −1 | 0 | 1,3 | 2,4 |

Each entry is separated and lies within one step of its input.
The three separating pairs 02, 03 and 13 stay separated across
all choices in each row. Choose a common row per position by
independent fair coins. Different original words keep their witness,
and distinct descendants of the same word separate within an entry.
The expected number of resulting words in $N(A)$ is
$(3/2)^k|A|$, so a deterministic choice attains at least that.
This factor is sharp on the entire class of window restrictions:
$\{0,2\}^k$ has a product of five-vertex paths as neighborhood,
with a three-clique partition per path and a matching independent
triple. Here a three-clique partition means three parts, each a clique.

For a maximum code this gives $|D(A)|\ge(3/2)^k |A|$, even though
preselection failed. It is at least a $v^{-\gamma}$ gain for
$\gamma=\log(3/2)/\log(7/4)$ on the averaged cut. This does not by
itself force an overfull code: the guaranteed fraction from averaging
is only $(6/7)^k$. For k proportional to n the cut can be exponentially
small. [Controls](../checks/four_window.py) verify the map and all
constant comparisons. The proof uses the actual C7 alphabet and
does not extrapolate to W32.3, pentagon controls or Haemers.

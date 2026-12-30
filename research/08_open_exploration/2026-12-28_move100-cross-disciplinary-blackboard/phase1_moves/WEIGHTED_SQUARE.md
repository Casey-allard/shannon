# Retaining unequal multiplicities through the product

[Class labels](CLASS_LABELS.md) averaged over translates. [Phase 23](PHASE23.md)
decomposed label weights into a ring and adjacent pairs for a different
inventory rule. Here keep the actual label weights through the square.
The [GLn reading](../G259.md) suggested revisiting products before averaging.
Neither construction below assumes any theorem about automorphic forms.

## Seventeen occurrences suffice conditionally

Use the one-label compatibility rule on five pairs. Let $a_i$ be the
number of occurrences at i. For any separated $W\subset C_7^k$, choose
every product of occurrences with label tuple in W. Different tuples
separate on a block forcing compatibility. For identical tuples use a
block of differing occurrences. Thus
$$
 D_{5k}\ge\sum_{w\in W}\prod_{i=1}^k a_{w_i}.
$$
This is valid at every length and the resulting classes can be repeated.
Restricting W to a single type loses at most a factor $(k+1)^7$ in
weight if the best type is used, by grouping by the seven counts.

For $a=(1,2,2,3,3,3,3)$ take the rows of a two-site code to be
$\{0\},\{2,4\},\{6\},\{1,3\},\{5\},\{1\},\{3,5\}$. Its weight is
$1+10+6+15+9+6+18=65$. **If physically realized**, this gives
$R\ge(65\cdot7^{10})^{1/20}>3.259828$.
The 18 threshold in Class labels is for its averaging inequality only.

There is an exact classification of when the weighted square gives
65 for total 17 with each separated triple of weight at most eight.
Put $e_i=8-a_{i+2}-a_{i+4}-a_{i+6}$. The sum is five and
$a_i=1+e_{i-1}+e_i$ by substitution. These are five extra adjacent
pairs with repetitions. The score expands as

* one per word of W, at most ten since every double row contains at most three,
* at most three per extra pair in each coordinate, hence at most 30,
* at most one per product of two extra pairs, hence at most 25.

Consequently the threshold for beating $3.2588588840205$ by this
square is its maximum 65. It is attained exactly when the zero
indices of e include two consecutive indices and a third distinct
index. The [checker](../checks/overlap_square.py) generates all 980
tens by the double-row rule, then tests equality of all required
strips and cells for every possible support of e. This is independent
of the actual positive multiplicities. The same test extends to
different inventories by choosing the two supports separately.

For total at most 16 and maximum triple weight at most eight,
the clique and ring decomposition of Phase 23 gives at most eight
cliques if the maximum is eight. If it is smaller the total is at
most 16 and the decomposition uses $d=N-2a$ rings when positive
and $a-3d$ isolated points, where a denotes the maximum triple.
In fact $a\le7$ implies $N\le16$, $d\le2$ and replacing each
ring by its Lovász price less than 3.5 still costs at most eight.
This upper bound concerns products using label separation alone.
Extra physical distinctions are always allowed.

## Five overlapping ordinary codes

The earlier [single pendant](../../../06_socratic_steps/socratic_step19_blackboard/blackboard/port_capacity_round1.md)
and [physical interfaces](INTERFACES.md) use fixed alphabets.
Here five separated sets on the same physical sites can supply
a construction with unequal weights and a different pendant at
each index. Alternatively the elements of the sets can be entire
compatible permutations.

Use indices modulo five. Group elements by their **exact** set of
memberships. Write $P_i=\{i,i+1\}$, $Y_i$ for the complementary
triple and $X_i=\{i\}$ for a singleton. Discard other masks for
now. Distinct elements whose masks intersect separate. In a
product we therefore only need one coordinate with different
intersecting masks, or different elements in the same mask pattern.

Use two such collections, possibly different. Let $j=2i$ (or use
any slope $\pm2$ and shift). In a five by five grid take

1. $(P_i,P_j)$ on the diagonal given by this permutation,
2. $(P_u,Y_j)$ with $u=i\pm1$ and $(Y_i,P_v)$ with $v=j\pm1$,
3. $(Y_k,Y_l)$ at every unused cell.

The signs can vary independently. At each cell the two indices
are fixed. A change of indices can fail to separate only between
two P masks at distance two on each changed coordinate. Two changed
coordinates require two diagonal cells, which separate by the slope.
For one changed coordinate the P indices along that row or column
are consecutive. This also explains why using offset one instead
of two for the column change in the diagonal formula can fail.
For example $(P_0,P_0)$ conflicts with $(P_3,Y_0)$.

For each diagonal cell freely add **one** of
$(P_i\cap P_u,Y_j)$ and $(Y_i,P_j\cap P_v)$, choosing the more
valuable one. These intersections denote singleton membership
masks. The first insertion need only be checked in column j, where
it meets both P masks and every remaining Y mask. The second works
in the same way by rows. Two insertions of opposite kinds can fail
only where their row and column both use a P, hence only at the
same diagonal cell. The checker optimizes signs and this extra
choice jointly at each diagonal cell.

With no singletons write $|Y_i|=c_i$, $|P_i|=d+c_i$, $C=\sum c_i$
and $m=C+2d$ for $d\ge0$. Each original set has m words after
restriction. Use primes for the second inventory. The score is
$$
 mm'+dd'.
$$
Start with $CC'$ and expand each selected P as its Y weight plus d.
There are two P choices per column and row, giving $2dC'+2d'C$,
and five diagonal cross terms $5dd'$. The score is exact for the
abstract conflict graph allowing only the stated distinctions.
Indeed expand P as d free choices and $c_i$ choices paired with
the corresponding Y elements. Fixing a paired choice in one
coordinate leaves a clique there. The other coordinate then allows
at most two free indices. Fixing two paired choices allows one
word. With both coordinates free the ordinary pentagon square
allows five by the double-row bound. These are the same four terms.

In particular five such codes of size 367 on five sites with
$d\ge21$ would beat the benchmark. On ten sites $m=134753$ needs
$d\ge9678$ by the same formula. No such physical inventory is
claimed. For unbalanced data the checker recovers 134753 on the
earlier single-pendant example. With no singleton use, masks of
size at least four or triples missing nonconsecutive indices can
also be taken as a common separated core. They intersect every
retained mask and each other. A separate check is needed when
singletons are used.

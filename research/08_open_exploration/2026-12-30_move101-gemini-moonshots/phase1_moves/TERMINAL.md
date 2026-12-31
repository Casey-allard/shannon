# Common weights for the last symbol

The [three matchings](BIDIRECTIONAL.md#forced-matches-with-a-specified-last-difference)
are necessary at growth above 3.317. First test whether the absolute
normalization and reverse rule alone keep their smallest mass low.
Then retain maximality when deleting the **last** symbol. The
[unweighted recursion](TRIANGULAR_COLORS.md#two-roots) optimizes
two independent branches. For the forward norm they compete for
one system of weights.

## A control at unbounded lengths

Use $p=3/2$ and $B_n$ from [Opposite orders](BIDIRECTIONAL.md).
Take any maximizer $M$ of $B_{n-1}$ for $n\ge4$, with optimizing
law $\mu$. Write $b=B_{n-1}$. Appending any of 0, 2, 4 freely
preserves the reverse rule and triples the norm, so $B_n\ge3b$.
The [subset inequality](CAUSAL.md#the-same-word-is-needed-on-both-sides)
bounds every atom of $\mu$ by $1/b$. Partition $M=U\sqcup V$ at
the partial sum nearest one half in any ordering. Then
$$
 \min(N(U),N(V))\ge b(1-1/b)/2\ge 13b/27 .
$$

Use exactly these root, middle and last-symbol combinations.
The middle words always range over the indicated subset.

| Root | Middle | Last |
|---|---|---|
| 6 | $U$ | 0 |
| 0 | $V$ | 0 |
| 1 | $U$ | 6 |
| 5 | $V$ | 6 |
| 3 | $M$ | 6 |

Distinct middle words separate. For a fixed middle the root
letters are either 6,1,3 or 0,5,3, both separated triples.
The final parity is constant, the middle has the reverse rule
of $M$, and the final symbol determines the first parity.
This gives a separated reverse-tree code $S$.

There are infinitely many $n$ with $B_n/b\le3.318$ since the
limiting root is at most $T<3.318$. At every such $n$, matching
equal middle words across 6 and 1, or across 0 and 5, pairs
identical optimizing laws. Appending a constant changes neither
norm nor probabilities. The lesser of these two masses is at least
$$
 ((13/27)/3.318)^{3/2}>0.054 .
$$
For the third comparison delete a minimum weighted vertex cover
of cost $D$. The surviving middle subsets of roots 6,0,3 are
pairwise disjoint within $M$. With $r_i=(N(S_i)/B_n)^p$ and
$s=r_6+r_0+r_3$, the subset inequality, superadditivity and
Jensen as in the matching proof give
$$
 r_3\ge s(1-D/s)^p.
$$
Here $r_3=(b/B_n)^p>0.16$ and $s/r_3\ge1+2(13/27)^p>1.66$.
Thus $D\ge r_3[s/r_3-(s/r_3)^{1/3}]>0.16(1.66-1.2)>0.054$.

Yet $N(S)/B_n\le5/3$ just by adding the five row norms.
Along the same lengths $N(S)\ge b$ so the exponential rate is
capacity. The three separate flows can all cross the final
wrap at once even with the true shorter denominator. The missing
hypothesis is high one-step growth.

## An exact variational identity

Extend $N$ by its forward recursion to nonnegative leaf values
on all words, using zero for an absent word. At each internal
prefix $v$ choose a nonnegative pair $u_v$ of unit $\ell_3$ norm.
Define
$$
 h(x)=\prod_{j=1}^n u_{x_{<j}}(\pi(x_j)).
$$
Write $h(A)=\sum_{x\in A}h(x)$. Norm duality at each node gives
$N(f)=\max_h\sum_x f(x)h(x)$ since the two subtrees of different
letters can optimize independently. Let $b_k(h)$ be the maximum
of $h(A)$ over separated sets covered by $k$ reverse parity trees
of length $n$. Then
$$
 \boxed{ B_{n+1}=\max_h(2 b_1(h)+ b_2(h))
           =\max_{A,D} N(2\mathbf1_A+\mathbf1_D) . }
$$
Here $A,D$ are individually separated, covered respectively by
one and two reverse trees. They need not be disjoint.

Indeed last parity is constant. If odd, each of 1,3,5 leaves
one reverse tree and the last step simply sums the leaf values,
giving at most $3b_1(h)$. If even, 2 and 4 each give one reverse
tree. The 0 and 6 branches are disjoint with separated union
since the last letters are confusable. Their union uses two
trees. Conversely repeat the same maximizing $A$ at both 2 and 4.
Partition a maximizing $D$ according to its two trees and append
0 or 6 respectively. The new set is separated and the reverse
rules can depend on that final symbol. This realizes the expression
at fixed weights. Maximizing the weights finishes the proof.

Consequently a maximizing pair and supporting weights can always
be chosen with both individual weighted optima attained at once.
Write $a=b_1(h)$ and $d=b_2(h)$ for that choice. Since
$d\le2a$ and $a\le B_n$, growth above 3.317 implies
$$
 a>0.82925 B_n,\qquad d>1.317 B_n,\qquad
 d-a>0.317B_n+3(B_n-a).
$$
The last inequality retains the price of changing the supporting
weights away from those best for a single tree.

## A discrete version with no optimization over probabilities

Let $K_n$ be the largest cardinality of a separated set obeying
one forward and one reverse parity rule simultaneously. Its
exponential rate is capacity by the [grid](BIDIRECTIONAL.md).
Use indicators of forward trees for $h$ instead of norm supports.
The same proof gives
$$
 K_{n+1}=\max_h (2b_1(h)+b_2(h)).
$$
Indeed every prefix must now be in one common forward tree and
the final parity is constant. Conversely the final symbol never
interferes with prediction in the earlier prefix. Words outside
the support of the indicator can be dropped. Thus $a,d$ are
integers and the three strict inequalities above hold with
$K_n$ in place of $B_n$ when $K_{n+1}>3.317K_n$.

On $D$ connect two words if the letters at their **last**
difference have opposite parity. An independent set here obeys
one reverse rule, since any violation occurs on a common later
suffix. The graph consists of isolated vertices and disjoint
complete bipartite graphs. To see this read the trie from the
right until the first node with both parities. All words going
through opposite parities there are joined. Neither side can
have any internal edge, since this would make a triangle and
$D$ has a cover by two independent sets. Distinct first mixed
nodes give no edges between them. This description also works
with arbitrary nonnegative weights.

Let $m$ be the sum over these mixed nodes of the smaller side
weight, using the same $h$ as above. The heaviest subset of $D$
obeying one reverse rule weighs exactly $d-m$. Hence with
$e=a-(d-m)\ge0$ and $L=K_n$ or $B_n$ respectively, the growth
excess over three at the maximizing weights is exactly
$$
 2a+d-3L=m-e-3(L-a).
$$
Here $e$ allows the best one-tree competitor to use **other**
words. All quantities use the same weights. The test is
$m>0.317L+e+3(L-a)$. This is a different matching from the
three comparisons at the front. The edges here lie **inside a
separated set**, and in the discrete version their first differing
symbols necessarily have equal parity. First and last differences
must therefore be distinct.

### How to retain both endpoints in the discrete test

At growth above 3.317 both endpoints are even. An odd endpoint
would allow only three branches, each of size at most $K_n$.
One can take a maximizer with identical sections at last letters
2 and 4 by copying the larger to the smaller. The copied letters
are isolated from all other allowed last letters, the last parity
is unchanged and the reverse rules can depend on the last symbol.
Apply the same operation at the first letter. It preserves the
identity just obtained at the last letter.

In fact an inequality holds for **every** separated set $S$ in
both trees of length $n+1$, $n\ge1$. Call a word a corner word
if its initial and final letters are both in $\{0,6\}$. Let $u$
count those words. Then
$$
 |S|\le 3K_n+u.
$$
For an odd endpoint this was just proved. For even endpoints,
the first letters 2 and 4 account for at most $2K_n$ words.
Fix one last letter $z=2$ or $4$ and remove it. Among this
section let $s_z$ count words starting with 0 or 6. These words
alone form a length $n$ code in both trees. Keep them and copy
the larger of the two first-letter sections to each of the new
first letters 2 and 4. This works since all first parities are
even, the reverse predictions of later sites never use the
first symbol and the forward rules after each new first letter
can be copied separately. Isolation gives separation. Therefore
$K_n\ge 2s_z$. The two such counts together contribute at most
$K_n$. The only words still uncounted are corner words.

### A necessary failure of prediction in the middle

Put $c=3.317$. If $\Theta(C_7)>c$, take unbounded strict records
of $K_j/c^j$ (with $K_0=1$), writing $j=n+1$. Every maximizer
then has
$$
 u\ge K_{n+1}-3K_n>(1-3/c)K_{n+1}>
 (c^2-3c)K_{n-1}=1.051489 K_{n-1}.
$$
The middle words obtained by removing the two endpoints of
the corner words are distinct and separated since the endpoints
are mutually confusable. They lie in two forward trees indexed
by the first symbol and two reverse trees indexed by the last
symbol. Form two graphs on these middle words. Join a pair in
the first graph for opposite parity at its first difference,
and in the second for opposite parity at its last difference.
Both graphs are disjoint unions of complete bipartite components
and isolates as above. The union has independence number at most
$K_{n-1}$.

Consequently its minimum vertex cover has size at least
$u-K_{n-1}>0.051489K_{n-1}$. Since taking the two individual
covers together suffices, **one direction** has a matching of
size greater than $0.0257445K_{n-1}$, by pairing the smaller
shore into the larger one in each component. The endpoint
labels in that direction must differ on the matched pairs.
This conclusion does not force both directions to carry such
a matching.

An eventual way to delete at most $0.051489K_{n-1}$ middle
words to restore both predictions on these corners of some
maximizer at each strict record would therefore prove
$\Theta(C_7)\le3.317$. The middle words must be considered with
the rest of their maximizing code. A bare two-tree allowance
in each direction forgets the other sections.

On the pentagon there is only one isolated even letter. The same
copy argument bounds $s_z$ by $2K_n/3$ and gives
$|S|\le(5/3)K_n+u$ for even endpoints. At $c=\sqrt5$ the
analogous coefficient $c^2-5c/3$ exceeds one too. Thus the
presence of prediction conflicts by itself is compatible with
theta equality. The arguments use neither a general strictness
claim on the Haemers graph nor multiplicativity on W32.3.

## Exact optimization on the four middle sets

Here is a way to preserve the compatibility that was dropped
in the corner count. For length $n+1$ use four individually
separated sets $A,D,E,C$ of length $n-1$, allowed to overlap
across sets. Require

* $A\cup D$ in one forward tree and $A\cup E$ in one reverse tree,
* $E\cup C$ in two forward trees and $D\cup C$ in two reverse trees.

Then
$$
 K_{n+1}=\max(4|A|+2|D|+2|E|+|C|).
$$
For the upper bound choose even endpoints and clone 2 and 4
at both ends as above. Even at a tie this is possible since
$3K_n$ is attained by appending an independent even triple.
For clarity, if the other endpoint is odd, relabel its three
odd possibilities injectively by 0,2,4. This preserves separation
and the two predictions. In the resulting array of middle sets
take $A$ at 2,2, $D$ at first letter 2 and final letter in
$\{0,6\}$, $E$ in the transposed positions and $C$ in the corners.
Within each set the omitted endpoint choices are confusable,
so projection is injective and separated. Each first letter
allows one forward rule on the middle, each last letter one
reverse rule. This proves the constraints.

Conversely attach 2 and 4 wherever there was an isolated letter,
taking both choices independently. Select 0 or 6 at the first
endpoint according to membership in the two forward trees,
and likewise at the last endpoint according to the reverse
trees. Resolve ties arbitrarily. Words from different sets
separate at an endpoint. Within a set distinct middle words
separate, and repeated copies differ at an isolated endpoint.
The two predictions hold because the first letter identifies
the forward rule, the last identifies the reverse rule and both
endpoint parities are constant. This proves the formula.

For a maximizer give the reverse conflict graph of $D\cup C$
weights $2\mathbf1_D+\mathbf1_C$. Write $m_R$ for the sum of
the lesser shore weights as above. If $I$ is a heaviest independent
set there, replace $A,E$ by $D\cap I,C\cap I$. This preserves
every constraint. Hence
$$
 2|A|+|E|\ge 2|D|+|C|-m_R,
 \qquad m_R\ge K_{n+1}-3(2|A|+|E|).
$$
The symmetric result is
$m_F\ge K_{n+1}-3(2|A|+|D|)$ on $E\cup C$ with forward conflicts
and weights $2\mathbf1_E+\mathbf1_C$. Each parenthesized quantity
is at most $K_n$ by fixing an isolated endpoint. Thus **both**
weighted sums exceed $0.317K_n$ at the stated records, now
including the adjoining sets. Since each lesser shore sum is
at most half the total weight, adding the two inequalities also
gives $|C|\le4|A|$.

The bounds leave the simultaneous issue open. For example,
at the level of real counts alone the product proportions
$1,x,x,x^2$ for $x=T-2$ are consistent with the size bounds
at consecutive ratios $T$. Such numbers supply no separated
middle sets. To get a strict upper bound from these tests one
must use additional compatibility, for instance between the
two families of mixed nodes and physical separation.

[Finite controls](../checks/terminal.py) check the constants,
the two-tree graph decomposition and the four-set reconstruction
on one middle letter. The proofs for arbitrary lengths are analytic.

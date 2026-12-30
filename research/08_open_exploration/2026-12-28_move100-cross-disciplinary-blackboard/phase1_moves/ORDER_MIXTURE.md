# The cost of forgetting which coordinate separated first

[Ordered trees](ORDERED_TREE.md) use a fixed order for every pair.
[Last note](LAST_NOTE.md) uses nonnegative pair entries without a
global mixture of nonnegative squares. We ask for that global mixture
**after** combining orders. This changes the exponential cost.
A second result below uses a single actual code and retains both
sides of every difference histogram, including rare events.

Let $T=\vartheta(C_7)$, $c=\Theta(C_7)$, $u=1/(2\cos(\pi/7))$.
Use the one-letter difference law
$$
 b(s)=(1+2u\cos(6\pi s/7))/7 .
$$
It has $b(0)=1/T$, vanishes at $\pm1$, is positive elsewhere,
and has nonnegative Fourier transform. In a given coordinate order
draw from b until the first nonzero symbol, then fill the rest
uniformly and independently. Call the resulting law P. Thus the
all-zero atom is $T^{-n}$. If the first nonzero symbol a follows
h zeros the probability of that particular vector is
$$
 T^{-h} b(a)\,7^{-(n-h-1)}. \tag{1}
$$
P has nonnegative Fourier transform. For a nontrivial character,
let j be its last nonzero index. A divergence before j contributes
zero by uniformity and the transform is
$T^{-(j-1)}\widehat b(\xi_j)$. Every mixture Q of orders therefore
gives a positive semidefinite, entrywise nonnegative pair matrix
$7^{-n}Q(y-x)$ supported on equality and separated pairs.

## The global nonnegative factorization price

Let D(Q) be the least factor D with $\nu\le DQ$ pointwise for
some probability law $\nu$ obtained by mixing differences of two
independent draws from the same nonnegative probability vector.
Equivalently the associated pair matrix of $\nu$ is completely
positive. Average the factors over common translations in one
direction, and normalize the vectors in any nonnegative square
decomposition in the other. All factors must be supported on
separated sets by the zeros. Thus $D(Q)\ge T^n/A_n$ by collision
on the diagonal. The semidefinite relaxation costs exactly one.

Take $n=md$. Use d orders that visit the blocks in the same order
but apply the same cyclic rotation inside each block, mixed uniformly.
Write $Q_d$ for the mixture. Then
$$
 (T^d/A_d)^m\le D(Q_d)\le
 \frac{d\,7^{d-1}}{\min_{a=\pm2,\pm3} b(a)} (T^d/A_d)^m . \tag{2}
$$
Indeed the first differing **block** must separate. The tree of
prefix blocks therefore has at most $A_d$ children at each node.
This proves the stronger diagonal lower bound. For the upper bound
use a uniform translated tree with $A_d$ choices per parent and mix
over the translations. After j equal blocks, each exact difference
diverging in the next block has probability at most
$A_d^{-j}7^{-(n-(j+1)d)}$ by fresh suffix translations. At least
one rotation puts a separating coordinate first in that block.
Apply (1) and $T^d\ge A_d$. Equality of the entire word contributes
exactly the claimed diagonal ratio.

Consequently the limiting log price per site for one order is
$\log(T/3)$. For $d\to\infty$, $d=o(n)$ the price per site tends to
$\log(T/c)$, even if d grows arbitrarily slowly along these lengths.
For the uniform mixture $\bar P$ over all orders the same limit
holds. Average the domination in (2) over permutations, and use
the ordinary diagonal lower bound. A remaining partial block of
length less than d costs at most $\exp(O(d))$ by taking fixed
letters there. Alternatively the all-length result follows below.

Conditioning a nonnegative factorization on the sampled order is
therefore invalid in general. If each order had its own normalized
factors supported on its own possible differences, the mixed
diagonal mass would be at least $3^{-n}$. Joint factorization
beats that exponent since $c>3$. The pentagon gives a check:
two synchronized rotations in pairs suffice for zero limiting log
price at $\sqrt5$, whereas one order costs $\log(\sqrt5/2)$,
using its analogous one-letter law. No uniqueness is needed.

## Every signed difference type of a single code

For a separated code E let $p_E$ count the type of the difference
of two iid uniform words. A type records all seven multiplicities,
including signs. Let p denote the type law of (1), independent of
the order. Write
$$
 D_n^{\rm type}=\min_E\max_{a:p(a)>0}
 \max\{p_E(a)/p(a),p(a)/p_E(a)\}.
$$
A missing required type costs infinity. Then
$$
 \lim_{n\to\infty} n^{-1}\log D_n^{\rm type}=\log(T/c). \tag{3}
$$
There is also a stronger realization statement. Replace the zero
probability in b by $1/R$ and rescale the nonzero part proportionally,
$3\le R\le c$. The resulting target $p_R$ is attained to factors
$\exp(o(n))$ **in both directions for all types at once** by one
sequence of codes. The all-zero comparison proves the lower bound
in (3). For the upper bound take $R=c$ and compare (1) term by
term. The ratio is between a fixed positive constant and a constant
times $(T/c)^n$. Symmetrizing differences of a uniform code over
all permutations now gives the all-length upper bound for $D(\bar P)$.

### Construction

[Earlier suffix counts](RARE_READINGS.md#the-entire-distance-distribution-on-the-exponential-scale)
controlled a projected histogram on typical masks. Here even types
with no equal positions must occur. A small initial block supplies
independent repetitions for those types.

Write $n=g+d^2$ with $d\sim\sqrt n$ and $g\sim d^{3/2}$, for
instance take the largest d with $d^2+d^{3/2}\le n$. In g letters
build a guard code containing $\lceil e^{g/4}\rceil$ disjoint ordered
pairs of each type containing a separating symbol. Greedily translate
a representative pair of each prescribed difference to avoid all
earlier words. Each earlier word forbids at most $2\cdot3^g$
translations, and there are only polynomially many types. Use just
these guards. Their count A has $\log A=o(n)$.

In d letters start with a separated code of size $R^{d+o(d)}$
by taking a subset of a maximum code. Insert one pair per required
d-type by the same greedy rule, deleting original words conflicting
with any insertion. At most $2^d$ original words conflict with
one inserted word since its confusable cube splits into $2^d$
cliques. Thus the final size B still has $\log B=d\log R+o(d)$.
After each guard use an independent translated d-level tree with
B choices per node as in [Branch order](BRANCH_ORDER.md), in fixed
block order here. The size is $AB^d=R^{n+o(n)}$.

### Mean comparison

For a nonzero target type a, split its probability by the number h
of initial zeros and the separating symbol s at divergence.
Each summand is $R^{-h} b_R(s)$ times the probability of the
required remaining type under uniform letters. In the code split
by the first differing block, starting after l letters and of
length w (g or d), and the ordered label pair in that block.
Each such choice has probability $R^{-l}\exp(o(n))$ uniformly:
it is $A^{-2}$ for a guard pair or $A^{-1}B^{-j-2}$ after
a shared guard and j equal ordinary blocks. After divergence
the suffix difference is uniform over the random translations.

Every code term can be bounded by the target term with $h=l$ and
any separating s of the block. Prescribe the other $w-1$ symbols
of that block in the uniform tail at cost at most $7^{w-1}$.
For the reverse bound take the block containing the target
divergence. Complete its type using the necessary zeros, s and
a composition for the rest of the block maximizing the conditional
suffix-type probability. This is at least the average over uniform
completions. The required pair exists. The mismatch in prefactors
costs $\exp(O(g+d)+o(n))$. There are only $\exp(o(n))$ terms in
either expansion. Hence mean type frequencies agree within
$\exp(o(n))$ uniformly. The zero type is deterministic.

### One realization

For each type select one largest target summand and one matching
code term as above. At a guard divergence keep all prescribed
replicas of the chosen type. At an ordinary divergence keep the
chosen pair at every parent of that level. In either case there
are at least $\exp(g/4)$ independent suffix experiments. Their
normalized contribution in expectation already suffices within
$\exp(o(n))$.

For a suffix of m blocks let Z be the fraction of ordered pairs of
leaves in its two independent trees with the required difference
type. Its mean p is the uniform type probability. For two independent
pairs of label paths, let i count the initial block parents reused
on **both** sides. For $1\le j\le m$,
$\Pr(i\ge j)=B^{-2(j-1)}$. Expose the first pair and the reused
initial segment of the second. The second difference after i blocks
has an independent fresh shift on at least one side at each block.
Thus its conditional success probability is at most $7^{di}p$,
the cost of prescribing its first i blocks. The first success
probability is p for every fixed path choice. Hence
$$
 \mathbb E Z^2/p^2\le 1+7^d\sum_{j=0}^{m-1}(7^d/B^2)^j
 \le 1+2\cdot7^d
$$
eventually, since $R^2>7$. Empty suffixes need no estimate.
Chebyshev over the independent replicas loses at most a factor two
with failure probability $O(7^d e^{-g/4})$ per type. Markov's
inequality bounds all full type frequencies above by their means
times $e^d$ except with vanishing probability. Both conclusions
hold simultaneously over the polynomial number of types.

## Implication for the next proof

This crosses the information and harmonic approaches. At equality
a single family would reproduce every nonnegative permutation-invariant
pair statistic of the explicit theta law on its exponential scale,
even with n-dependent weights, since the same two bounds survive
summation. This is a conditional realization, not a proof of equality.
Cancellation in signed tests and consistency of several pairs sharing
a word are outside the argument. A lower bound on the nonnegative
factorization cost exponential in n for the symmetrized law would
prove strictness. The ordered zero pattern alone overcharges that
cost. Conversely a subexponential domination would prove equality
by its diagonal alone.

## Test before increasing the number of sampled words

A finite exchangeable list, with domination imposed only on distinct
indices, is too weak even with exponentially many entries. Take
$m\le\lfloor(7/3)^n/4\rfloor$ and draw points successively uniformly
outside all earlier confusable cubes. At every step at least three
quarters of the ambient space remains. The difference between any
two fixed distinct entries therefore has mass at most
$4/(3\cdot7^n)$ per vector by conditioning on the earlier history.
Shuffle the list uniformly. All differences separate, and the
symmetrized target at every separated vector is at least
$\min_{s=\pm2,\pm3} b(s)7^{1-n}/n$ by putting one separating
symbol first. Thus even this whole list meets the upper domination
test on distinct indices with a polynomial factor. It does not
supply the diagonal of iid draws. The next question concerns
**simultaneous moments with repeated indices**, as in
[the square involving two pairs](PAIR_SQUARE.md), retaining
positive squares of sums over all words and arbitrary slack
$\exp(o(n))$. Testing one prescribed completion would be insufficient.

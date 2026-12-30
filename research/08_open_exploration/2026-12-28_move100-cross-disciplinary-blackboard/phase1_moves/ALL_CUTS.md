# Exact sparse exception exponent, even against every static order

The loss in [untouched prefixes](SPARSE_TABLES.md) came from
assigning a separate body tree to each suffix. Instead share each
suffix across an entire separated color. Then remove the choice of
one cut by using a seed outside the specified prefix. This combines
[Feedback order](FEEDBACK_ORDER.md) and [Many orders](MANY_ORDERS.md).
Unlike a projection entropy estimate it supplies a completion for
**each** assigned prefix after fixing the tag.

Use the notation of Sparse tables, $G=\log7$, $C=\log\Theta(C_7)$,
$D=D_{KL}(a\Vert5/7)$, $H=C-D$. Let $k_n^{all}$ maximize over
separated codes the fewest prefix exceptions needed to force more
than $\lfloor an\rfloor$ errors, allowing the adversary to choose
any permutation after seeing the code but **before** seeing letters.
For $0<a\le1/4$,
$$
 \boxed{\lim_n n^{-1}\log(1+k_n^{all})
 =\lim_n n^{-1}\log(1+k_n(a))=\max(0,H).}
$$
The upper bound already holds without changing the order. For
$H>0$ take any $0<\lambda<H$ and choose v satisfying
$$
 \lambda<v(G-D)<H.
$$
There is slack on both sides. Thus throughout the proof one can
use a slightly smaller tolerance $a'<a$ and its divergence D'
in place of D, retaining $\lambda<v(G-D')$ and
$vG+(1-v)D'<C$. We build a code defeating every table with at
most $\exp(\lambda n)$ exceptions.

## First proof for one order

Let $m=\lfloor vn\rfloor$. Partition all length-m strings into
at most $\exp(m(G-C)+o(n))$ separated classes. Indeed uniform
translations of a maximum code cover the space with this many
copies by a union bound, then use first membership.
On the suffix use the separated code from step 1 of the
[stronger construction](SPARSE_TABLES.md#a-stronger-construction-using-the-untouched-prefixes).
For every default sequence of pairs it has at least
$\exp((n-m)(C-D')-\epsilon n)$ matches at tolerance $a'$,
with epsilon below the strict surplus. Color these suffix words
independently uniformly by the prefix classes. For any default
and color the failure probability is doubly exponentially small
since $(1-v)(C-D')>v(G-C)$. Union bound over colors and defaults.

Join all prefixes and suffixes of the same color. Different suffixes
separate, and equal suffixes require prefixes in one separated
class. Sequential counting gives $\exp(m(G-D')+o(n))$ compatible
prefixes within budget for *any* causal prefix requests. Each
suffix exception names just one prefix. A compatible prefix avoiding
them all has a matching suffix of its color, proving the claim.

## One code for all orders

For clarity use the following concrete roundings. Reserve
$h=\lceil n^{4/5}\rceil$ tag sites, $l=\lceil n^{1/2}\rceil$
seed sites and blocks of size $d=\lfloor n^{1/4}\rfloor$.
Increase h by less than d to get whole blocks. Put
$J=\lceil\exp(n^{7/10})\rceil$ independent copies on the same
non-tag coordinates with distinct fixed tags over zero and two.
Inside each copy permute those coordinates uniformly for the seed
and ordered blocks. Use every ternary seed over zero, two and four.
At every subsequent parent use an independent uniform translate of
a maximum separated d-code. Each copy is separated by first
divergence, and distinct copies are separated by tags.

Fix any set P of m prefix positions. With probability at least
$\exp(-O(l))$ the seed misses P entirely and every block contains
at most $(v+\delta)d$ positions from P for small fixed positive
delta. Indeed each seed draw avoids P with conditional probability
bounded below, and then each block count has hypergeometric mean
at most $(v+o(1))d$ with exponentially small upper tail. For the
latter, the probability that any j specified draws are all marked
is at most the marked fraction to power j. Expanding the exponential
moment therefore gives the usual binomial Chernoff bound. Union
bound over blocks.

Given such a permutation, prescribe every non-tag prefix letter
and any suffix default lists. In each block require all p prefix
positions exactly and allow at most $a'(d-p)$ misses elsewhere.
The expected number of good children per parent is
$$
 A_d 7^{-p}\Pr(\mathrm{Bin}(d-p,5/7)\le a'(d-p))
 =\exp(d C-pG-(d-p)D'+o(d)),
$$
uniformly positive exponentially by the slack and choice of delta.
The count is at most $7^d$. Given Z surviving parents, independence
and Chebyshev bound the probability of fewer than Z survivors at
the next level by $7^{2d}/Z$ for large n. Starting from $3^l$
this gives at least one half survival probability for large n.
To obtain simultaneity split the seeds into groups of size
$\lceil3^{l/2}\rceil$, ignoring remainders. The same argument
still gives success at least one half per group, independently.
Failure is doubly exponentially small in l. Union bound over at
most $7^n21^n$ prescriptions. Thus each copy has probability
at least $\exp(-O(l))$ of handling this P in full. Independence
across J copies beats the at most $2^n$ cuts. The common tag length
and untested seed length are sublinear. The size has log $nC+o(n)$.

Now choose any order and table. Fix a good copy **for its cut P**
before counting assignments. Read tag positions in the prefix at
their fixed values, charging them as misses. The remaining prefix
positions still face a causal pair at each step, hence have
$\exp(vn(G-D')+o(n))$ acceptable assignments. Choose one avoiding
all suffix exceptions. The copy supplies a completion for the
suffix defaults, charging seed and all remaining tag sites as
misses. Total losses are at most $a'n+o(n)<an$.

## Consequence

The exponent gives no unconditional improvement to C. Its whole
curve for fixed orders is determined by size alone after optimizing
over separated packings. A quadratic saving at the theta radius is
still sufficient for strictness, but the proposed order change
cannot by itself identify one. Both proofs work on the pentagon
with its own D, C and alphabet size, using a binary seed and tags.
No uniqueness of optimal blocks is assumed, including for keyed
powers. The threshold parameters here use cycles, not W32.3 or
Haemers graph hypotheses.

## How much order feedback can one protect?

Even for **any prescribed** $p_n=o(n)$, one can build a sequence
attaining H when the reader chooses the first $p_n$ positions
adaptively and then fixes the remaining order from their answers.
This strengthens the fixed-order claim. It does not handle every
sublinear budget with the same sequence.

Let $p=p_n$ and increase h by p before rounding. Use all $2^h$
binary tags with independent copies. For each P and each subset
of at most p tag sites and any assignment of zero or two on them,
require a good copy with those values.
There are at least $2^{h-p}$ independent candidates per demand.
The previous union bound works even with $3^h$ times as many
demands. The own-copy size exponent is unchanged, as is that of
the union.

Run the reader on p hypothetical zero responses. Its first m
positions are now known since eventually $p<m$. Pick the good
copy for this P and the queried tag sites. Fix all first p letters
to zero and charge them as misses. This leaves $m-o(n)$ free
prefix letters and the same exponential margin in both counts.
The resulting word realizes the hypothetical responses. Thus
the exception exponent remains H even if the reader knows the
construction and chooses the probe rule. The [adaptive attack](QUERY_EXCEPTIONS.md)
queries the **whole** tag, whose length exceeds this prescribed p.

## One sequence for all sublinear initial probes

A further union removes the budget dependence above. For each
fixed $\lambda<H$ use its strict slacks to reserve a **constant**
small positive fraction $\delta$ of tag sites instead of h. Use
all binary tags on these sites. Protect any initial adaptive
probe depth at most $\delta n/2$. Round the tags up to a block
boundary as before. The proof still works for sufficiently small
$\delta$ by these explicit margins.

* There are at least $2^{\delta n/2}$ candidate copies with
  a prescribed pattern on the queried tags. The cut proportion in the body is at most
  $v/(1-\delta)+o(1)$, so choose $\delta$ small enough that
  the good block condition retains positive slack.
* At least $(v-2\delta)n-O(1)$ prefix letters remain free.
  Require $(v-2\delta)(G-D')>\lambda$ and $a'+2\delta<a$.
  This pays for all tags, initial probes, rounding and seed.
  Querying fewer positions is allowed by committing to the
  remaining order early.

Take a sequence of such fixed designs indexed by j with
$\lambda_j\uparrow H$. At length n place the first $\lfloor\log n\rfloor$
designs on the same body, separated by distinct binary outer tags of
length $O(\log\log n)$. For a design below its existence threshold
use a singleton instead. Fix any $p_n=o(n)$ and any $\lambda<H$.
Choose one fixed j with $\lambda_j>\lambda$. Fix its outer tag,
charge its positions as misses, and simulate all probes there
deterministically. The rest of the initial probes on the body are
eventually fewer than its protected linear budget. Removing outer
positions induces a body order with causal requests. If the time
of an outer query depends on earlier answers, the defaults after
deletion can vary during the probing phase. This is harmless since
the proof charges every probe as a miss. After the probes the
order is fixed, so the suffix has a fixed list of defaults.
The number of exceptional suffix prefixes does not increase on
the fixed branch. Slack absorbs the outer tags and the rate
difference. This proves the simultaneous statement.

This union is a **different** code sequence from the short-tag
example in [Query exceptions](QUERY_EXCEPTIONS.md). To attack
every branch by reading its full inner tag can require a linear
budget. The union still permits a fully adaptive reader to choose
the appropriate strategy separately on each outer branch.

# Messages surviving either orientation

[Hidden octave](HIDDEN_OCTAVE.md) left open whether its two halves
could both serve [full triple requests](ORIENTED_TRIPLES.md).
Local identities alone cannot be substituted into an n-site
product. Instead split first, restore symmetry, then count **good
hits** using [M100.192](ARBITRARY_HITS.md). This avoids assuming
that the discarded words are negligible in any particular request.
The result applies below theta as well.

## Exact operational identity

Let U be the uniform type on n sites. Use the rounded tables and
pair table from the oriented triples argument, along multiples of
42. A request specifies **any** ordered pair of ambient strings of
that pair table, and either orientation. Its set S consists of all
third strings completing the prescribed triple table. These strings
lie in U. Write
$$
 h=H(\pi_+)-H(\rho),\qquad R=\Theta(C_7).
$$
Every S has size $\exp(nh+O(\log n))$ by multinomial counting,
with $h\simeq1.51984$. The [checker](../checks/common_messages.py) bounds the mean conditional
collision probability below $3/7$. Jensen gives a lower bound on h by
its negative log, so the claimed exponent is positive. The receiver knows only the channel output.
The request is available to the sender.

Use a single separated set on n body sites and $o(n)$ further
channel uses for tags. All bodies lie in U. Each word carries one
binary label and one of K messages, both fixed functions of the word.
Demand that **every** request admits **every** (label, message)
choice. Require the two populations to match all harmonic and
coordinate tests of Hidden octave on the full words, including tags.
No harmonic conditions are imposed separately inside each message.
Then the maximum achievable asymptotic log K per site is
$$
 \boxed{h-\log(7/R)}. \tag{1}
$$
Thus the exponential message count per site is approximately
2.12827 to 2.16668 in the current corridor. The bit is additional
to K in the finite count, contributing zero to the limiting rate.
Tags distinguish codewords, not requests, and count in the length.

**Upper bound.** Fix one orientation. By permutations each body
in U belongs to exactly the same fraction $|S|/|U|$ of all
requests. Sum the required $2K$ occurrences over the requests.
For M physical words, including possible repeated bodies,
$$
 2K\le M |S|/|U|,\qquad M\le R^{n+o(n)}.
$$
This is why changing from pairs internal to a candidate code to
all ambient pairs matters. Neither regularity of an induced graph
nor attainment of theta is assumed.

## A construction for arbitrary prescribed tests of sufficient size

In fact for any family of at most $\exp(O(n))$ subsets of U
with $\log|S|\ge nh-o(n)$ uniformly, $h>\log(7/R)$,
the same rate is achievable as a lower bound. The family is
fixed before building the code. The symmetry used for the upper
bound need not hold in this generality.

Take $n=bt$, with b a multiple of 42 and $b,t\to\infty$.
A subsequence suffices for achievability. Put
$q=A_b/7^b$, where $A_b$ is maximum block size. At each parent
use a fresh independent uniform translate of a maximum block
code. The resulting tree has $A_b^t=R^{n-o(n)}$ leaves, each
ambient string present with probability $q^t$. Restrict to U
and apply the exact counting split of Hidden octave in each
tree, even allowing two empty halves for small trees.

For clarity we may increase both test fractions slightly above
.0179 and .29 since the two counter exponents are strictly
below $\log(3.258)<\log R$. This absorbs any $o(n)$ tags.
The number discarded is bounded **deterministically** by
$\exp((\log R-\delta)n)$ for some $\delta>0$. The expected
number before splitting is $q^t|U|=R^{n-o(n)}$.

Apply a uniform coordinate permutation to the whole tree and
independently swap the two labels by a fair coin. Fix a test S,
put $\mu=q^t|S|$, and write Z for the unsplit number in S. Then
$$
 \Pr(Z\ge\mu/(4t))\ge1/(8t(1+2t^3/q))=e^{-o(n)}.
$$
Indeed the inverse permutation is distributed as a uniform
permutation followed by an independent cyclic block rotation.
Condition on the first permutation and apply the cyclic estimate
of [M100.192](ARBITRARY_HITS.md#a-tree-independent-of-the-test)
to the permuted S. Here $\mu$ grows exponentially. Restricting to
U leaves Z unchanged.

There is a dependence trap. The good rotation for a word could
correlate with deletions. Instead bound the probability of a large
loss **without conditioning**. By transitivity the expected number
of discarded words in S is at most
$$
 |S|\exp((\log R-\delta)n)/|U|\le\mu e^{-\delta n+o(n)}.
$$
By Markov the chance of losing even $\mu/(8t)$ is exponentially
small. Hence with probability $e^{-o(n)}$ at least one half has
at least $\mu/(16t)$ hits. The coin gives this lower bound with
probability $e^{-o(n)}$ to either specified half. No independence
between deletions and good rotations is being claimed.

Pool L independent trials with distinct tags in letters 0 and 2.
Taking L equal to $n^2$ times a uniform reciprocal success bound
rounded up suffices by the union bound. It uses $o(n)$ tag sites.
Both labels match all required tests because within each trial
the common tag multiplies harmonic moments by the same phase and
cylinder indicators by the same constant. Every request in each
half has at least $m=\min_S q^t |S|/(16t)$ words.
Assign each word independently a uniform message among
$K=\lfloor m/n^2\rfloor$. A fixed choice is missing with
probability at most $e^{-n^2}$, so all choices occur simultaneously
for some assignment. The physical channel recovers the word
by separation and thus its two labels. This proves (1).
The body of each message need not be unique across trials.

## At the theta endpoint

For this special pair and triple family, if $R=T$ then the same
split can meet the stronger relative count conclusion from
[oriented triples](ORIENTED_TRIPLES.md#making-all-completions-simultaneous).
Use its tree lengths, conditional weights and clipping. For any
fixed permutation the weighted count in each half is dominated
by the full tree count for permuted contexts. Permute both fixed
strings by the inverse permutation. This preserves their pair
table, the common weight l, and the conditional row weights
in $[0,1]$ of sum w. For every fixed permutation and either label,
raising the pointwise domination to power p and averaging over
the tree gives the original upper bound $[p(b+1)T^b]^p$.
The bound is independent of the permutation. Before clipping the unconditional mean
is $(1-o(1))q^t l|S|/2$ by transitivity and the discard estimate,
with l the common product weight. The mean is $e^{-o(n)}$.
Clipping loses at most $U_0 2^{-p}$ for the original threshold
$U_0=2p(b+1)T^b$, $p=n^2$. Use the smaller means to choose L
as in that proof. Indeed for nonnegative X,
$\mathbb E(X-U_0)_+\le\mathbb E X^p/U_0^{p-1}$, and the
probability of any clipping in the pool is bounded by the number
of trials times the number of requests times $2^{1-p}$. Chernoff gives $(1+o(1))Lq^t|S|/2$ hits in
**each** population for every pair and both orientations. This
addresses the simultaneous count objection. No exact equality
between the two integer extension counts is implied.

## Consequence for the search

The shortfall of (1) from E in the oriented triples paper equals
$\log(T/R)$ exactly. A loss from requiring the hidden bit, the
common message map, or both orientations cannot account for this
shortfall. The same construction works for any prescribed
exponential collection of sufficiently large tests, even with no
orientation geometry. A stronger obstruction must use properties
of a packing beyond these separate lower counts. In particular,
requiring a **single word** to serve two requests is different
from requiring a common decoded message. Their intersection can
be a new test, so its volume must be checked first.

The placement argument needs a coordinate orbit of full exponential
size, transitive block translations and test counter growth below
the actual code rate. With no hidden bit the latter condition
drops out. It works with the pentagon, including nonlinear keyed
blocks, using its own rate. The heptagon counter bounds are not
asserted for the pentagon, W32.3 or G27.

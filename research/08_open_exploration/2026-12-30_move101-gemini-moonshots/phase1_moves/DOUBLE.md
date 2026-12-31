# Simultaneous parity transfer and the cost of exact complements

The [causal tests](CAUSAL.md) require a shared optimizing law
on each row. We test the assumption that realizing those laws on
actual suffixes makes the local tests incompatible. The earlier
[width criterion](../../../05_exact_theta_stages/stage26_theta_c7/dual/cycle3_box_gluing/CATALYST_DIMENSION.md)
concerns induced graphs alone. Here we impose sequential parity
transfer as well and distinguish the complement of a power from a
power of a complement.

## All edges can transfer perfectly

Give each of the seven letters a four-symbol label. For each
center in $0,2,4,6$ use one coordinate, assigning **6** to the
center, **1** to both neighbors and **0** elsewhere. The endpoints
6 and 1 are separated and both are confusable with 0. The centers
cover the cycle edges. Thus two distinct labels separate exactly
when their indices are neighbors. The first difference for any
neighboring pair has opposite parities. Indeed at every coordinate
the only unequal same-parity pair possible is 6 and 0, whose
indices cannot be neighbors.

Use words consisting of a root letter, its label and any word
of a common separated tail $B$. The code is separated. Each
adjacent comparison has $R_e=h(t)$ at every split. Each
distance-two comparison has a perfect matching by identical
tail words, simultaneously in both directions. The maximizing
tail law works in every row. In [causal notation](CAUSAL.md)
the overlap equals the entire available mass $R$.

At $g=1/3$ the largest norm of a separated union of whole rows
after puncturing the root is $2^{2/3}N(B)$. Only neighboring rows
can be combined and their first difference splits by parity.
The whole code has norm $\|(4,3)\|_{3/2}N(B)$, a ratio strictly
above $7/2$ by the strict power mean inequality. Yet relative
to the **global** shorter optimum each row has normalized value
at most $3^{-4}$ by prepending four independent ternary letters
of constant parity to the tail. All seven edges fail the global
growth test. In particular a perfect fraction of available overlap
does not guarantee the absolute load required at a record.

## Simultaneous realization at arbitrary depth

Put $G=C_7^{\boxtimes d}$, $d\ge1$. For every vertex of $G$ use
one star coordinate as above, taking open graph neighbors for
symbol 1. Write $L(u)$ for the resulting label. The suffix graph
on these labels is exactly $\overline G$. The words $(u,L(u))$
are separated. On **every** prefix clique the label symbols at
each coordinate are determined by their parity within that clique.
If the center is present, all others are neighbors. Otherwise
only 0 and 1 appear. Hence for every law on the prefixes and
every clique report $Y$ generated from the prefix $U$, the label
conveys $H(U\mid Y)$ through causal parity. This follows by the
chain rule since each symbol is determined by its parity and the
report, and the label identifies the prefix. An independent
common tail preserves the assertion.

For each clique $K$, $N(L(K))^p=|K|$ since every branch splits
only by parity. Consequently even the joint family of all
clique-union norms can saturate the superadditivity inequalities
at once. A local argument using such unions must account for
the ambient optimum or some other resource.

### Physical width of this induced graph

The minimum width $m$ realizing $\overline G$ in a heptagon power
satisfies
$$
 \lceil 7^d/2\rceil\le m\le7^d .
$$
This also holds when full causal transfer on every clique is
required. The construction proves the upper bound. Two closed
neighborhoods in $G$ cover at most $2\cdot3^d<7^d$ vertices.
Thus the complement has diameter at most two. As in the width
criterion, each physical coordinate takes values in three
consecutive residues, so separates only the two shores of a
biclique of $G$.

Count ordered pairs differing by one in either direction at
**every** site. There are $14^d$. For one orientation of a
biclique, each projected pair of shores has all cross symbols
equal or adjacent. There are at most two ordered adjacent pairs
between those projections. For a singleton shore this is immediate.
If both have size at least two, any two symbols on one side must
have two common closed neighbors, forcing them adjacent and the
opposite side contained in that same edge. Thus one physical
coordinate covers at most $2\cdot2^d$ ordered pairs. This proves
the claim. The earlier [W9.2](../../../01_spectral_and_upper_atlas/upper_attack_v6/gen3/wild/gen3_phase_d.md)
also studies $(\overline{C_7})^{\boxtimes d}$, a different graph.

## A robust result for arbitrary subsets and cuts

[The small-cut obstruction in bucket 101](../../2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/FIBERS.md)
warns against inferring global separation from tests on small
cuts. Start instead with a cut $A,B$ of all $n$ coordinates and
write $s_A(x,y)$ for the number of sites in $A$ separating the
pair, and similarly for $B$. The following extraction does not
require full support on either side.

**Lemma.** Let $k=o(n)$ be nonnegative integers. Suppose every
pair in a family $F$ has $\min(s_A,s_B)\le k$. For **every** law
on $F$, some subfamily of mass $\exp(-o(n))$ projects to a clique
on one of the two sides. The loss is uniform over families, laws
and cuts.

**Proof.** At each stage condition the law on the retained
subfamily. Call a site active if two letters in its support
separate. Inactive sites remain inactive.

First suppose two independent draws have $s_A>k$ with probability
at most $1/n$. Then $\mathbb E s_A\le k+1$. At each site of $A$
delete from its marginal support the less probable endpoint of
every separated letter pair, marking the union of deletions.
The remaining symbols form a clique. If the separation probability
at that site is $z$, the marked mass is at most $14\sqrt z$,
since each smaller probability is bounded by the square root of
the corresponding product. The mean number of marked sites in
a word is at most $14\sqrt{n(k+1)}=o(n)$ by Cauchy–Schwarz.
At least half the law has at most twice this many marks.
Fixing their positions and exact letters costs only $\exp(o(n))$
possibilities by the binomial bound. A largest cell gives the
desired clique on $A$.

Otherwise specify $k+1$ separating sites in $A$ and their ordered
letter pairs. There are at most $\binom n{k+1}28^{k+1}=\exp(o(n))$
possibilities. One resulting rectangle has product probability
at least
$1/(n\binom n{k+1}28^{k+1})$. Both shores therefore have mass
$\exp(-o(n))$. Across the rectangle every pair has $s_B\le k$.

Draw independently from the two conditional shore laws. At each
active site of $B$ mark the cheaper endpoint of each separated
**cross** pair, using its probability on its own shore.
Now the sum of expected mark counts on the shores is at most
$28\sqrt{nk}$ by the same argument. At each site the unmarked
supports are cross-confusable. For $k=0$ there are no marks.
For either shore fix a pattern of marks and their letters on
a cell of at least $\exp(-o(n))$ conditional mass as above.
Discard from the activity count the union of the two patterns
temporarily, of size $O(\sqrt{nk})$. At every other site at most
one shore is active. Indeed two separated symbols in one support
have at most one common closed neighbor in the heptagon. If
there were $b$ active sites of $B$, some retained shore has at
most $b/2+O(\sqrt{nk})$ active sites there.

Repeat on that shore. For any fixed number $t$ of rounds the
total loss is $\exp(o(n))$, and either the first case finished
or at most $n2^{-t}+O(\sqrt{nk})$ active sites of $B$ remain.
Fix all remaining active letters at cost at most seven to that
power. The limsup of the worst normalized negative log retained
mass is at most $2^{-t}\log 7$ for every fixed $t$, hence zero.
This order of limits avoids accumulating an uncontrolled error
over a growing number of rounds.

For any fixed finite confusability graph one can instead count
active **pairs** of a site and an unordered nonedge occurring in
its support. The unmarked shores cannot both contain the same
nonedge at the same site. This halves that count up to the same
order of error, with constants depending on the alphabet.
There are at most a constant times $n$ such pairs initially.
Fixing the remaining active sites still finishes the argument.

### Exact exponential size and a coloring obstruction

Let $a=|A|$, $b=|B|$, $l=\max(a,b)$ and $\Theta=\Theta(C_7)$.
Among **separated** families satisfying the lemma's pair condition
the maximum size is
$$
 \exp(l\log\Theta+o(n)).
$$
Apply the lemma with the uniform law. On a clique cell the other
projection is injective and separated, of size at most $\Theta^l$.
For the reverse bound use an optimal code on the larger side and
constant letters elsewhere. In particular a balanced cut gives
rate $\sqrt\Theta$. This also bounds the mass of such a family
under the [causal maximizing law](CAUSAL.md#the-same-word-is-needed-on-both-sides)
on a length $n$ maximizing set by $\Theta^{l-n}\exp(o(n))$.
Indeed the subset norm is at least its probability times the
whole norm and at most its cardinality. No coincidence of
ordinary and causal maximizers is needed.

On an arbitrary family form the graph $D$ joining pairs with
$s_A>k$ and $s_B>k$. Its chromatic number and the minimum number
of cells covering the family, each projecting to a clique on
either side, agree up to $\exp(o(n))$. Such cells are independent.
Conversely apply the lemma greedily inside each color class to
the uniform law on uncovered words. A uniform fraction
$\rho_n=\exp(-o(n))$ disappears each time, requiring at most
$1+(1+n\log 7)/\rho_n$ cells per class.

For a separated code of size $M$ this implies
$$
 M\le \chi(D)\Theta^l\exp(o(n)).
$$
If at balanced cuts of maximum codes one could color with
at most $c^{n/2+o(n)}$ colors for $1<c<T$, then $\Theta\le c$.
A bound for **all** separated codes at a prescribed balanced cut
cannot do it. In length $2d$ use $(u,2u)$ for all $7^d$ words
$u$ with arithmetic modulo seven. This is separated as doubling
takes differences of one to differences of two. Both projections
are bijections, so every clique cell contains at most $2^d$ words.
Thus $\chi(D)\ge(7/2)^d\exp(-o(d))$ even though the code rate is
only $\sqrt7$. This is sharp in exponent since a random product
of edges on one side covers each word with probability $(2/7)^d$
and greedy covering costs only a polynomial factor more.
The lower bound applies to this cut. It does not control a cut
chosen after seeing the code.

## Every balanced cut can fail exponentially close to the optimum

Take $d=\lfloor n/2\rfloor$ and $N=5^d$ independent uniform words of length $n$.
The expected
number of confusable pairs of indices, including duplicate words,
is at most $N(45/49)^d/2=o(N)$. For every choice of $r=d$ sites
and every product of edges on them, the number of hits
is binomial of mean $N(2/7)^r\ge (10/7)^d$. With probability tending
to one all counts are at most twice their means by the exponential
binomial tail and a union bound over at most $2^n7^d$ choices.
Simultaneously the pair count is $o(N)$ by Markov's inequality.
Delete one endpoint per bad pair. We obtain a separated code $P$
of size $(1-o(1))N$ with all the upper counts preserved.

Now fix **any** separated code $S$ in length $n$ and a probability
law on it. Translate $P$ by a uniform word modulo seven. For each
$x\in S$ the chance of being confusable with some translated word
is at most
$$
 |P|(3/7)^n\le(45/49)^d .
$$
Choose a translate losing at most this much probability, remove
all conflicting old words and insert the entire translate.
The resulting code is separated. Translation permutes product
edge boxes, so on **every** balanced cut a clique cell on either
side captures at most $2N(2/7)^d$ inserted words. The covering
equivalence forces $\chi(D)\ge(7/2)^d\exp(-o(d))$ on every such
cut. Uniformity follows from the uniform loss in the lemma.

Starting from a maximum code with uniform law retains at least
$1-(45/49)^d$ of maximum size. Starting instead with a causal
maximizer and its optimizing law retains at least that fraction
of the maximum norm by the subset inequality and monotonicity.
Only the inserted code was translated. Its own causal norm need
not be translation invariant. In particular if the optimal growth
exceeds 3.317 by a fixed margin along a sequence, this example
still exceeds 3.317 there eventually.

Thus even choosing the best balanced cut does not rescue a
whole-code coloring test on arbitrary capacity-rate sequences.
This argument leaves open the behavior of exact maximizers.
It also identifies a weaker sufficient target that only asks for one
large family. For some fixed $1<c<T$, find in each
sufficiently long maximum code of size $M$ some balanced cut and
a family of at least $M c^{-n/2}\exp(-o(n))$ words with
$\min(s_A,s_B)\le k=o(n)$ for every pair. The size theorem would
give $\Theta\le c$. By extraction this is equivalent at exponential
scale to finding a clique cell of that mass. The same implication
holds for a causal maximizing law with probability in place of
relative size. No existence result at that threshold is proved.

The extraction and size proofs apply to the pentagon including
keyed products and require no strictness there. The random example
uses the heptagon constants. Nothing assumes multiplicativity
for the W32.3 trade or the Haemers graph.

[Finite checks](../checks/double.py) exhaust the one-site support
pairs, four-center and depth-two label tests and verify the doubling
and random construction constants. The asymptotic arguments above
are analytic.

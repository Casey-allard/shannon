# Completion with one missing word across two Ocean seeds

Use the [pinned Ocean word list](../G267.md#reproduction).
Let W be the 367-word seed and Y its first rotation. Put
$S=W\cap Y$, $L=W\setminus S$, $R=Y\setminus S$.
Then $|S|=32$ and $|L|=|R|=335$. Adjacency below includes equality
unless we say otherwise. A block is five physical heptagon sites.

**For every positive m**, a separated code of size $367^m-1$ in
$(W\cup Y)^m$ has a unique completion there. All words addable
from the entire $7^{5m}$-word physical space form a clique. Even
if we may insert many unrestricted candidates together, only
one message can be gained. The initial code may use both seeds
arbitrarily, with no prescribed product or switching rule.

[Escape](ESCAPE.md) starts from one seed and allows a bounded number
of deletions at a step on its specific alternative alphabet.
[Layer decoding](LAYER_DECODING.md) optimizes two layers but does
not determine the missing physical word. Here the starting alphabet
has 702 words and the proof needs both expansion and the shape of
the uncovered tests.

## Completing missing edges

Consider two disjoint separated layers of size M joined by a
bipartite conflict graph. Assume that deleting any one vertex on
each side leaves a perfect matching, and that a separated set using
both sides has size at most $M-k$ for $k\ge1$. The first assumption
extends every real edge to a perfect matching. It also allows a
matching containing any one specified fictitious edge if that edge
is added. Assume at least one real edge.

On n sites a separated family has size at most $M^n$ by taking
products of matched pairs. Call its deficit D. Complete the graph
by declaring every opposite pair confusable. If two different
messages now conflict, take such a pair with the smallest number
d of coordinates using absent edges. Then
$$
 D\ge d(k+1)-1. \tag{1}
$$
At the other coordinates fix a matching having both selected
symbols in one edge, also possible for equal symbols. Restrict
to these particular edges and project them away. This slice has
deficit at most D relative to $M^d$, since all the other slices
in that partition have size at most $M^d$ as well. Projection is
injective because removed symbols are coordinatewise confusable.

On the d remaining sites match the two distinguished symbols to
each other and use genuine edges for all remaining pairs. This
partitions the slice into $M^d$ cells. A cell with two occupants
must use all d fictitious edges by minimality. Thus only the
center can have two, and it has exactly two since they must be
opposite on every axis. Each of the d axis lines through the
center projects injectively to a separated set on its varying
coordinate. Otherwise a completed conflict would need at most
$d-1$ missing edges. Both sides occur on that coordinate. Hence
each such line has at most $M-k$ occupants and at least $k+1$
empty off-center cells. The lines overlap only at the center,
which has surplus one. This proves (1).

For L and R here, as well as for the two 330-word heavy sets of
[Interfaces](INTERFACES.md), the [checker](../checks/interface_bound.py)
finds a perfect matching, then contracts its pairs and directs
every edge from its left index to its right index. The digraph is
strongly connected even after any one index is removed. For a
nonempty left set X missing at least two indices, its neighborhood
contains its matched indices and at least two more. Otherwise
remove the unique outside neighbor, if any, violating strong
connectivity. A set missing just one index reaches the whole right
side. Thus Hall holds after any opposite deletion. For a mixed
separated set the left part X must miss at least two indices, so
its total size is at most $M-2$. A left vertex of degree three
attains the bound with all its right nonneighbors. Thus $k=2$.

Split any starting family by the positions and values of its
common letters in S. Different sectors are separated. With n
noncommon positions a sector holds at most $335^n$ and these
bounds sum to $367^m$. They are simultaneously attainable using W.
With total deficit one each sector has deficit at most one, so (1)
shows that the code remains separated after completing L against R.

## Exact freedom at full size

In each full sector number both sides by the same M indices via
any perfect matching. There is one word above every index string
u. The sequence of side choices $b(u)$ is admissible exactly when
every two distinct strings u,v have some position i with
$$
 u_i\ne v_i,\qquad b_i(u)=b_i(v).
$$
Necessity follows from (1), sufficiency from within-side separation.
This gives a construction without a required temporal order. It
also identifies exactly which additional comparisons have to be
broken by a code using missing edges.

## Why a single hole factors

Draw a test independently at each position. Each of the 32 common
singletons has probability $1/367$ and each pair in $L\times R$
has probability $1/(367\cdot335)$. A letter is selected with
probability $1/367$. The completed separation implies that each
test tuple selects at most one codeword. The event E of selecting
none has probability $367^{-m}$.

On fixing every test except one, the possible selected letters
on the remaining site form a separated set in the completed graph.
Indeed all other coordinates already lie in test cliques. A nonempty
fiber of E therefore has probability at least $1/367$ on this site,
as every available letter removes a disjoint $1/367$ of the mass.

Let P denote the product test law and Q its conditioning on E.
By the relative entropy chain rule and conditioning reducing entropy,
$$
 m\log367=D(Q\Vert P)
 \le\sum_i\mathbb E_Q D(Q_{i\mid -i}\Vert P_i)
 \le m\log367 .
$$
The last inequality holds since each conditional is the original
law conditioned on its nonempty fiber. Equality in the first
inequality makes each site independent of its future given its
past, hence all sites independent by induction. Thus E is a
rectangle since P has full support. Each factor is the missing
test set for a one-site code of size 366. Those letters use one
side and common letters only. Its complement in test space is
either a common singleton or all pairs incident to one missing
side letter. Consequently E consists exactly of tests containing
a unique word y. That word completes the code, and no other word
inside the alphabet can do so.

## Unrestricted insertions

The checker verifies on every five-letter input that both seeds
are maximal. For either seed the only outside letters touching
exactly one seed letter are the same ten letters J. Their ten
contacts are distinct on each side and none are common letters.

For an unrestricted addable word z, take at each site all tests
whose **every member** touches its symbol. This choice set is
nonempty. A common neighbor gives a singleton, and in its absence
maximality gives neighbors on both sides. The Cartesian product
of the choice sets lies inside E, since a selected word would
conflict with z. Thus each choice set lies in the corresponding
factor of E.

At a singleton factor there must be just that common contact
and no opposite pair of contacts. At least one seed therefore
has only that contact, forcing the symbol to be the common
letter itself. At a factor incident to a left letter there is
no common contact, and every left contact is that letter since
a right contact exists. The right case is symmetric.
Thus the symbol is the missing letter or its unique J alternative,
when one exists. These two are confusable. Taking products proves
the clique assertion. This is a necessary list of candidates,
not a claim that every combination is addable.

The theorem does not constrain a code after an arbitrary number
of substitutions outside the starting alphabet. At deficit D
the entropy identity has slack up to $\log D$ for codes still
separated after completion. That alone cannot imply an exact
rectangular hole.

## Constructive completion of many holes under completed separation

There is a stronger filling operation if completed separation is
known. It does not require the Ocean incidence data. Take common
isolated letters and two sides of equal size M, with all opposite
pairs confusable. Put $q=M+|S|$. Use the test law above with
367,335 replaced by q,M. At every length m, any separated family
of size $q^m-D$ with $0\le D<M$ has a **unique** extension to
$q^m$ words in this completed alphabet.

For any site, fix a test t there. The selected words project
injectively to a separated family on the other sites. Let $d(t)$
be its deficit from $q^{m-1}$. For any perfect matching between
the sides, the sum of $d(t)$ over matching edges and common tests
is D. Thus some pair $(a_0,b_0)$ has $d(a_0,b_0)=0$.
Fix one such pair separately at each site.

Write F for the zero-one indicator of uncovered test tuples.
At any one site it is a sum of a function of the left endpoint
and a function of the right endpoint on pair tests, holding every
other test fixed. This follows by subtracting the sum of selected
word indicators from one. The slice at the chosen zero pair
vanishes identically. Thus
$$
 F(\ldots,(a,b),\ldots)=
 F(\ldots,(a,b_0),\ldots)+F(\ldots,(a_0,b),\ldots).
$$
Apply the identity independently at every pair position, leaving
common tests untouched. For each possible added word, its coefficient
is F evaluated on these specialized tests, using the first summand
for left letters and the second for right letters. A common letter
uses its singleton. These zero-one coefficients express F as an
exact sum of word indicators. They cannot overlap. Every indicator
has probability $q^{-m}$ so exactly D words were produced.
Any filling must avoid $a_0,b_0$ at that site since the corresponding
pair slice is full. The same evaluations therefore recover the
coefficients of any filling, proving uniqueness.

For the physical two-seed graph the hypothesis holds automatically
at deficit one. For larger deficits it is a real restriction.
Equation (1) implies that at $D<335$ any obstruction to using the
filling operation has a pair needing at most $\lfloor(D+1)/3\rfloor$
missing edges. No assertion about many unrestricted insertions
follows just from this unique completed filling.

Gemini checked the expansion and pointed out the same argument
for any number of equal layers with complete cross conflicts.
Use tuples choosing one letter per layer, a partition into M
such tuples, and the sum of the evaluations changing one entry of
a zero tuple at a time. The occupied-word indicators are additive
across the entries. This needs joint tuples. Pairwise matchings
alone cannot justify completing a physical graph of three layers.

## Two holes and unrestricted insertions

In the Ocean setting assume deficit two **and** separation after
completion. The filling above expresses the uncovered tests as
two disjoint rectangles, those selecting words y and w. At most
two arbitrary physical messages can be added.

For an addable z, its product of touching tests from the one-hole
proof is contained in their union. Products contained in just the
first rectangle give a clique of candidates, and likewise for the
second. Suppose a product meets both. Pick a site i where the two
rectangle factors are disjoint. Such a site exists. Fix a test at
i that meets the first factor. Varying all other sites freely in
the product shows that at every other site the product factor lies
in the first rectangle factor. The same holds for the second, so
i is unique. At these other sites a candidate meeting both is
therefore confusable with every candidate by the one-hole argument.

The two letters at i are different members of a single seed,
say W, since opposite stars always intersect. The checker finds
no pair of common letters that is the exact contact set of any
physical letter on either seed. If both letters were common, the
candidate meeting both would touch both of them and could not
have noncommon contacts on both sides (that would give a pair
test outside the union). This is impossible.

Thus at most one letter is common. Any candidate other than that
common letter must have a noncommon Y contact. Otherwise its only
Y contact is common, forcing that letter. Pairing each noncommon
W contact with a noncommon Y contact shows that the W contacts
are contained in the specified pair. A candidate meeting both
rectangles has both contacts. The checker verifies for each seed
that words touching exactly a given pair form a clique touching
every word whose only seed contact is in that pair. Thus candidates
meeting both rectangles all conflict with each other and with
both one-rectangle groups. This proves the assertion. In particular
a gain at deficit two requires the genuine physical mixed slice
in (1), and its minimal witness uses exactly one missing edge.

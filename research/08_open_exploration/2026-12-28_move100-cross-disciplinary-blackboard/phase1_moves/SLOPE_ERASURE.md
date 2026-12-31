# Turning a finite slope test into an ordinary code

Use $F_b=g-be$ and the geometric weights of [SHORTEST](SHORTEST.md).
All logs are natural. The following implications are unconditional,
for arbitrary length n and arbitrary input law, including conflicts.
The antecedents have not been achieved.

| b | physical rate s beaten if $F_b>0$ | c for the weighted test |
|---:|---:|---:|
| .64 | 3.25 | .9994 |
| .647 | 3.259 | .99992 |
| .65 | 3.26 | .99972 |
| .65 | 3.2619 | .999999 |
| .652 | 3.263 | .99994 |
| .6529 | 3.264 | .99998 |
| .6529 | 3.259 | .99922 |

More generally let S be any separated code and choose any probability
vectors $y_i$ with entries at least .01. For each row,
$$
 Z_b(S,y)=\sum_{x\in S}\prod_i a_{y_i}(x_i)>c^n
 \quad\Longrightarrow\quad
 \exists\,1\le k\le n:\ \alpha(C_7^{\boxtimes k})>s^k.
$$
The y need not be actual output marginals. The initial exponent
criterion $F_b>0$ does not require the .01 hypothesis.

## Proof

The [phase tree hull](PHASE_TREES.md) $P_s$ is the downward convex
hull of $U=\mathbf1/s$ and indicators of the seven edges.
For each row of the table,
$$
 a_y(j)=\tfrac13(6\sqrt{y_j y_{j+1}})^b,\qquad
 a_y\in P_s,\qquad \min y\ge.01\implies a_y\in cP_s.
$$
By the vertex proof there, test independent triples and rotations
of $w=(s-3)\mathbf1+(7-2s)\mathbf1_{\{0,2,4\}}$.
The first tests cost at most $(1-\min y)^b$ by AM-GM and Jensen.
For the last tests take a positive reference probability vector t,
write $p_j=w_j a_t(j)$ and use the supporting tangent of the
concave function $w\cdot a_y$ to get
$$
 w\cdot a_y\le(1-b)\sum_jp_j+
 \max_j\frac{b(p_{j-1}+p_j)}{2t_j}<c .
$$
For example at .65 and 3.26 take the first three numerators of
t to be 14608918, 15895819, 16525547 over $10^8$, followed by
their reversal and the remainder. [Exact checker](../checks/slope_erasure.py)
gives all seven tangents. A floating estimate proposes each rational
upper endpoint. Only the exact integer-power comparison certifies it.
Replacing terms by upper endpoints is valid because all coefficients
are positive.

Expand the dominating convex combinations independently at all
sites. A generator tuple with k uniform coordinates contributes
exactly the number of surviving messages divided by $s^k$ after
removing the common factor $c^n$ in the .01 case. Surviving words
at each other site are confined to one edge. Erasing all such sites
preserves separation and injectivity. A value above one in the
average therefore selects a tuple above one, necessarily with
$k>0$. No edge labels or selectors need to be sent. One may fix
one generator at a time by conditional expectation.

For the arbitrary-law version first move mass to endpoints on
conflicts as in SHORTEST. On the resulting code take actual output
marginals. The Gibbs formula gives $\log Z_b\ge F_b>0$ and we
use the unscaled membership. Repeating the resulting k-site code
proves the asymptotic rate. Conversely, if no code beats s then
every law has $F_b\le0$ and every weighted sum on the .01 domain
is at most $c^n$. The converse to the antecedent is not asserted.

## The same host survives deletion

For the [one-letter tables](SLOPE_TABLES.md) on a fixed nonempty
host H, let $A_m(H)$ be the largest number of paths of length m
starting in a clique and finishing in an independent set, with
unweighted tables. Set $A_0=1$. Then every such weighted sum with
$\min y_i\ge.01$ satisfies
$$
 Z_b\le c^n\max_{0\le m\le n} A_m(H)/s^m.
$$
Indeed a step restricted to an emission edge can be composed into
the next step without changing that step's letter. Two paths with
confusable starts and confusable retained letters that differ at
one or both transitions must end at distinct adjacent states. Hence the
composed table is legal and no two paths give one entry. A trailing
erasure composes into the preceding step by the same proof. With
all steps erased at most one path survives. Thus a weighted gain
forces an ordinary gain even with the original state space.

## A column outside the independent hull

The [checker](../checks/slope_erasure.py) supplies the complete
tables on $H=C_7$ and two y at $b=.64$. The first uses the
phase construction and the second a rotated ten-square. Starting
from the terminal singleton, the sum over all seven sources exceeds
$270231142604/90000000000>3.00256$. Uniform y on this same support
gives less than 2.83. The two-step column is outside STAB since an
independent set has size at most three. Averaging its rotations
gives a constant column with the same sum in every invariant convex
body. This sum does **not** count a physical code on two letters.
The starts are not a clique. The 31 triples separate with the
source included as an additional letter. Closing by a uniform
source letter would require sum above $3(7/6)^{.64}$ to beat one.

For comparison the polar of $P_{3.25}$ is an invariant body on
this host at .64. Indeed testing $Mr$ against a generator z of
$P_{3.25}$ amounts to pairing r with the binary phase output from
children z and $a_y$. Both lie in the hull. The binary calculation
in PHASE_TREES needs $10\le s^2$ and $s+7\le s^2$, both true.
This uses the checked 21-entry bound of [PHASE_ROWS](PHASE_ROWS.md).
Thus the example lies strictly between the independent hull and
a valid outer bound. Larger hosts remain necessary for this test.

## A stronger interval across all switching sequences on the seven-state cycle

Let $\tau_b$ be the supremum of the column sum on this host,
over all products ending at any independent indicator with
admissible parameters. Then
$$
 3.0372<\tau_b\le28/9\quad(.64\le b\le\beta),\qquad
 \tau_b\le3.095\quad(.65\le b\le\beta).
$$
For the lower bound one step already suffices. Emit letters
$0,\ldots,6$ respectively from the following sets of sources,
all ending at state zero:
$$
 \{0,2\},\{4\},\{1,6\},\{3\},\{0,5\},\{2\},\{4\}.
$$
Use $y=(14388,15496,15942,15942,15496,14388,8348)/10^5$.
Every base in the powers defining a is below one. The exact
checker verifies legality, admissibility and the strict lower
bound at .653, so they hold throughout by monotonicity.
Here $\beta<.653$ follows by the same log series as in
[the interior proof](INTERIOR_SLOPE.md).

For the upper bound write $K_t$ for the nonnegative polar of
$P_t$. Membership of $a_y$ in $P_s$ at a given b persists through
exponent one by convexity in b on every nonnegative functional.
At one the half-vector test is at most one by AM-GM and the
triple tests still pass. Take $(s,t)=(3.25,28/9)$ or
$(3.2619,3.095)$ in the respective ranges.

Check $M K_t\subseteq K_t$ by testing against generators of
$P_t$. Equivalently the binary phase output with one child from
$P_t$ and one from $P_s$ must belong to $P_t$. An edge child
is erased as in PHASE_TREES, leaving the unary test with price
at least t (or the zero-letter test). With both uniform, divide
the output counts by st. Triple tests use $10\le st$ and the
cut vertices use
$$
 (t-3)21+(7-2t)10=t+7\le st .
$$
This proves invariance and bounds all column sums. The two
children have different prices because only one is a fresh
letter. No assertion is made about arbitrary host graphs.

## Arbitrarily many components and a size requirement

The same two prices hold for a disjoint union of any number of
induced subgraphs of the cycle with each vertex replaced by a
nonempty clique. Between adjacent cliques put all edges. Tables
may mix components without any restriction beyond legality.
Require the sum of r on each replacing clique, padded by zeros at
absent vertices, to form a member of $K_t$ separately on each
component. This contains STAB and is contained in QSTAB.

Here is why different target components can share a bound.
Fix a source component. Sample one representative per target
clique proportionally to r there (arbitrarily at zero mass).
Keep transitions into representatives, and give each representative
the mass of its clique. Expected contributions equal the originals.
Collapse source cliques to their cycle vertices, summing all row
outputs in each. Confusable starts and letters from distinct
retained transitions force distinct adjacent target representatives,
necessarily in the same target component and different cliques.
This also precludes duplicate transitions after collapse.

Condition on the sampled representatives. Each target component's
mass vector is a convex combination of independent indicators
and rotations of one cut vertex w of $K_t$. Expand the choices
by linearity. For a rotated vertex relabel targets so all are
priced by the same w. For an independent indicator delete its zero
targets. Each surviving transition of this component is isolated
from **all** other surviving transitions in the source-letter
confusability graph, since no permitted rival can have a distinct
adjacent target. Replace its target by both ends of one edge
where w sums to one, duplicating the transition. This preserves
legality and weight. Now there is just one cycle table with
one target vector w. Its output belongs to $K_t$ by the preceding
two-price test. Average to conclude. Simply equating different
components' target prices would be unjustified.

A fixed list of small target graphs cannot generate all the
necessary bodies by this kind of labeling. More precisely,
suppose columns on H are dominated by convex mixtures of the
following assignments. Each vertex of H receives a clique
(possibly empty) in a graph on at most h labels, and adjacent
vertices receive disjoint completely joined cliques. Its value is
the sum on that clique of a QSTAB vector of the label graph.
Then the column sum is at most $h\alpha(H)$ since the preimage
of each label is independent and each label has weight at most one.

Take $H=\overline{C_7^{\boxtimes n}}$. Its independence number is
$2^n$. Each starting word can emit itself, one letter at a time,
and end at a common singleton. To implement this use states equal
to the remaining suffix padded by zeros. Adjacent sources have a
separating coordinate, so when emitted letters are confusable the
suffixes remain distinct adjacent states. Each state has just
one transition at that step. With uniform weights this reaches
a column of sum $(7/[3(7/6)^b])^n$. Consequently the representation
needs
$$
 h\ \ge\ \left(\frac7{6(7/6)^b}\right)^n.
$$
This grows even at the critical exponent. It concerns generation
from bounded label graphs, not general invariant sets. The example
suggests retaining whole complementary powers as available columns
before trying to compress other histories.

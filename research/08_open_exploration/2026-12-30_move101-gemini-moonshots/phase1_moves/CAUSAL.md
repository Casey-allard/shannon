# Causal parity and the shared suffix test

Here $q=2b+1$ is five or seven, $T=\vartheta(C_q)$, logs are
natural and $\pi$ uses representatives from zero to $2b$.
The [clique-only obstruction](PROJECTED_ENERGY.md) permits
fractional weights unrelated to any common continuation.
Keep actual separated sets. In particular, each row has to use
the same conditional law in its two incident mixtures.

## An exact capacity rate

For a random word $X$ on a separated set put
$$
 C(X)=\sum_j H(\pi(X_j)\mid X_{<j}),\quad
 \Phi_g(X)=H(X)-gC(X),\quad M_n(g)=\max_X\Phi_g(X)
$$
for fixed $0<g<1$. Write $N(S)=\exp\max_{X\in S}\Phi_g(X)$
where the maximum ranges over laws supported on $S$. Set
$N(\varnothing)=0$ and $N(\{\epsilon\})=1$. If $S_i$ are
the first-letter suffix sets, then for $p=1/(1-g)$,
$$
 N(S)=\left\|\left(\sum_{i\text{ even}}N(S_i),
                        \sum_{i\text{ odd}}N(S_i)\right)\right\|_p .
$$
Indeed the chain rule leaves the conditional suffix objectives
with their respective probabilities and a root term
$H(X_1\mid\pi(X_1))+(1-g)H(\pi(X_1))$.
Gibbs maximization inside each parity and then between parities
gives the formula. The optimal conditional laws on nonempty
rows are their own maximizers.

By [triangular coding](TRIANGULAR_COLORS.md), the uniform law
on a largest separated single-tree set has $C=0$ and the
single-tree rate is capacity. Also $M_n\le\log\alpha(C_q^n)$.
Thus $M_n/n\to\log\Theta(C_q)$ for every such $g$.
Under equality with theta there are unbounded lengths with
$M_{n+1}-M_n\ge\log T-o(1)$. In fact one may take records of
$M_j-j(\log T-\varepsilon)$ for $\varepsilon\downarrow0$,
giving the corresponding inequality for every preceding length.

## How much information arrives in future parity bits?

Let $U$ be the first letter, $V$ the suffix, and $Y$ a random
edge or singleton containing $U$, sampled using only $U$.
Conditional on $Y$, the suffix is separated and determines $U$.
Define
$$
 R(Y)=\sum_j I(U;\pi(V_j)\mid Y,V_{<j}).
$$
Then $0\le R(Y)\le H(U\mid Y)$ by the chain rule. The difference
is the sum of $I(U;V_j\mid Y,V_{<j},\pi(V_j))$.
The exact identity is
$$
 \Phi_g(U,V)=I(U;Y)-g H(\pi(U))+
 gR(Y)+\mathbb E_y\Phi_g(V\mid Y=y).
$$
Indeed $H(U,V)=I(U;Y)+H(V\mid Y)$ and the conditional suffix
parity cost increases by $R(Y)$ after replacing $U$ with $Y$.
The same identity holds for a prefix $U$ of length $d$, a report
on a clique of the strong prefix power and $C(U)$ in place of
the single entropy. At a record the left side minus the last
term is at least $d(\log T-\varepsilon)$ for every $d$.

### Sharp one-letter baseline

For root probabilities $r_i$, minimize $I(U;Y)$ over these
channels, calling the minimum $m(r)$. Then
$$
 m(r)=H(r)+\max_{a\ge0,\ a_i+a_{i+1}\le1}\sum_i r_i\log a_i .
$$
To check this, any posterior supported on a clique has entropy
at most its cross entropy against $a$ since the corresponding
coordinates sum to at most one. Conversely restrict to positive
$r_i$ and include singleton constraints. The log maximizer
has positive coordinates there. The multipliers $\lambda_e$
on tight clique inequalities satisfy
$r_i=a_i\sum_{e\ni i}\lambda_e$. They exist by strict feasibility.
Summing gives $\sum_e\lambda_e=1$. Use them as report probabilities
with posterior $a$ restricted to each tight clique. This realizes
the claimed equality.

Gibbs maximization as above now gives
$$
 \max_r\{m(r)-g H(\pi(U))\}
 =\log\max\left\{ b,
 \left\|((b+1)/2,b/2)\right\|_p\right\}.
$$
Indeed the norm is convex in $a$, so take a vertex. A fractional
component of the tight edge graph admits alternating perturbations
unless it is the entire odd cycle, forcing the all-half point.
The integral vertices are stable sets, with $b$ attained within
one parity. This accounts for both terms.

Choose $g_*$ by setting the displayed norm equal to $b$. There
is a unique solution since the norm decreases strictly from $q/2$
to $(b+1)/2<b$. For a maximizing law at a record and **every**
minimizing clique channel, we obtain
$$
 R(Y)\ge \frac{\log(T/b)-\varepsilon+
        M_n-\mathbb E_y\Phi_{g_*}(V\mid Y=y)}{g_*}.
$$
In bits the first term alone tends to approximately 0.6405 on
seven ($g_*\approx0.22671$) and 0.4784 on five. The suffix deficit
is nonnegative. These thresholds concern the maximizing law at
the chosen exponent. One cannot freely change that exponent for
the same maximizer.

## Three consecutive edges at the same prefix

Use $g=1/3$ here, so $p=3/2$. Take any separated $S$ of length
$n+1$ on seven symbols, write $a_i=N(S_i)e^{-M_n}$ and
$s_e=a_i+a_j$ on each cycle edge $e=ij$. The measured quantity
is the **actual** norm of each row, scaled by the global optimum
at the shorter length. For an edge with two nonempty rows take
the mixture of their maximizing laws with probabilities
$a_i/s_e,a_j/s_e$. Let $R_e$ be the parity information in the
suffix about this binary choice, defined as above with constant
report. Put $D_e=M_n-\Phi_g(V)$ for that mixture. It is nonnegative
since the adjacent rows have disjoint separated union. Then
$$
 a_i^{3/2}+a_j^{3/2}\le1,\qquad
 \log s_e=gR_e-D_e.
$$
For the first inequality, every mixture with split $t$ has score
at least the mean row score plus $(1-g)h(t)$ since $R_e(t)\le h(t)$.
Optimize over $t$. For the identity, the mean row score plus
$h(t)$ at the specified split equals $M_n+\log s_e$.
Empty rows satisfy the first inequality directly and give $s_e\le1$.

**Test.** If any three edges have $s_e\le1.01$, then
$$
 N(S)e^{-M_n}=\|(a_0+a_2+a_4+a_6,a_1+a_3+a_5)\|_{3/2}
 \le 3.317 < T .
$$
The strict comparison follows for instance from the cubic check
in [the slope proof](SLOPE.md). Hence at records approaching
theta **at least five edges**, including three consecutive edges,
must simultaneously satisfy
$$
 \tfrac13 R_e > D_e+\log(1.01).
$$
Indeed, two missing edges can break five marked edges into at
most two runs. A shared row uses the same maximizing law on both
incident edges, though the two mixture probabilities may differ.
Any such edge requires $D_e<\tfrac13\log2-\log(1.01)$.

In particular if every sufficiently long maximizing set has at
least three edges failing the displayed strict test (counting
empty rows as failures), capacity is at most **3.317** by iteration.
Under equality there must even be **positive density** of lengths
passing the five-edge test. All steps have growth factor at most
$L=\|(4,3)\|_{3/2}$ by $a_i\le1$. Thus the lower asymptotic
density of passing lengths for any choice of maximizers is at least
$\log(T/3.317)/\log(L/3.317)$ by telescoping. This is a necessary
condition. We have no universal upper bound on that density.

### Exact check of the seven-variable implication

Run `python3 -B -W error checks/causal_edges.py` from the campaign
with SciPy. [The checker](../checks/causal_edges.py) treats all 35
triples of edges. For each it builds an outer polytope. Each
nonnegative integer pair $u,v$ gives the supporting inequality
$u a_i+v a_j\le(u^3+v^3)^{1/3}$ by Hölder. Rounding the right
side upwards is checked by cubing integers. Include the three
rational weak-edge bounds. For each objective $c$, SciPy proposes
dual prices. The checker makes them nonnegative, corrects deficits
using individual coordinate bounds, then proves $A^T y\ge c$
and bounds the objective by $b^T y$ with integers. Solver status
alone never establishes a bound.

Write $E,O$ for the two row sums. By norm duality it suffices to
show $E+tO\le3.317(1+t^3)^{1/3}$ and its swap on $[0,1]$.
On every interval $[k/64,(k+1)/64]$ use the tangent to the convex
right-hand side at the midpoint $p/q=(2k+1)/128$. Its endpoint
values are
$$
 3.317\,\frac{q^3+p^3\pm p^2}{q(q^3+p^3)^{2/3}} .
$$
The code rounds the denominator upwards and checks both endpoints.
The left side is affine for each feasible vector so the inequalities
extend throughout each interval. These 4,550 verified endpoint
objectives cover the continuum. The number of objectives counts
shared endpoints once per orientation and triple.

### Why the shorter-length optimum matters

For seven take a proper three-coloring of the cycle and assign
distinct two-letter labels from $\{0,3\}^2$ to the colors.
After each root $i$ place its label followed by the same separated
code $B$. This is separated. On every incident edge the first
different label bit identifies the row by parity, so $R_e=h(t)$
at every split. The edge-union norm is $2^{1-g}N(B)$ whereas
the whole norm is $\|(4,3)\|_{3/2}N(B)$ at $g=1/3$.
Their ratio exceeds $3.5$ by the strict power-mean inequality.
The same root labels work with arbitrarily long tails of capacity
rate by using single trees. Thus comparison with just the largest
local edge union fails even asymptotically. Against the global
optimum, $e^{M_n}\ge9N(B)$ by prepending two independent ternary
letters of constant parity. All seven edges then fail the test.

This also shows why a result about all sequences of capacity
rate cannot simply replace the record quantifier. The pentagon
has the same label example using $0,3$, as well as capacity-rate
triangular codes from its diagonal and keyed products. The
seven-variable implication is specific to the heptagon. No graph
parameter for the W32.3 complement trade is introduced and no
general strictness result for the Haemers graph is used.

## The same word is needed on both sides

Continue with $p=3/2$ and a root factor $N(S)e^{-M_n}>3.317$.
Set $r_i=a_i^p$, $R=\sum_i r_i$, and let $\mu_i$ be the optimizing
law on row $i$. An empty row carries zero mass. Give each suffix
$w$ in row $i$ capacity $r_i\mu_i(w)$. This normalization differs
from the global maximizing word probabilities.

For each $i$, between rows $i-1$ and $i+1$ match equal or
confusable suffixes with these capacities. Take any maximum
fractional matching of mass $m_i$, independently for each $i$.
Write $l_j(w),u_j(w)$ for the loads to rows $j-2,j+2$ at $w$.
Then
$$
 \sum_{j,w}\min(l_j(w),u_j(w))>0.12 .
$$
This strengthens the separate matching sums for the causal
objective. It does not count distinct partners in the projected
suffix space.

First $R>3.08$. Write $e$ for the sum of even $r_i$. We have
$e\le3$ by the wrap-edge inequality and individual upper bounds.
If $R\le3.08$ and $e\le2$, Hölder gives
$E^p+O^p\le2e+\sqrt3(3.08-e)<3.317^p$.
For $2<e\le3$ use $r_0+r_6\le1$. Concavity of $x^{2/3}$ gives
$$
 E^p+O^p\le
 \left(2^{1/3}+2((e-1)/2)^{2/3}\right)^{3/2}
 +\sqrt3(3.08-e).
$$
Indeed equalize each even pair at fixed pair totals, then take
the wrap pair total as close as possible to $e/2$, namely one.
The first term has derivative
$\sqrt{2+2^{1/3}((e-1)/2)^{-2/3}}>\sqrt3$.
At $e=3$ the bound is less than $5.89+0.08(7/4)=6.03<3.317^{3/2}$
using $2^{1/3}<1.26$ and $3.26^3<5.89^2$. Both cases contradict
the root factor.

For any subset $B\subseteq S_i$,
$N(B)\ge\mu_i(B)N(S_i)$. This follows inductively by using
the same supporting functional in the norm recursion. At a
positive node the dual coefficients on the parity classes are
$(s/N)^{p-1}$ for class sums $s$ and node value $N$. A child of
value $v$ has optimizing probability $(s/N)^p v/s$, so the
resulting leaf coefficients are $N(S_i)\mu_i(w)$.
Also $N^p$ is superadditive on disjoint sets. Induct up the
tree, applying the triangle inequality to the vector of component
norms within each parity, then summing the two powers.

By bipartite flow duality a minimum weighted vertex cover costs
$m_i$. Delete it. The two remaining rows combine with the entire
middle row into one separated suffix set. If the deleted masses
are $d_j$ for $j=i\pm1$, the preceding bounds give
$$
 1\ge r_i+\sum_{j=i\pm1} r_j(1-d_j/r_j)^p,
$$
omitting zero terms. Sum and use Jensen with total outer weight
$2R$ and total deletion $\sum_i m_i$. Thus
$$
 7\ge R+2R(1-\textstyle\sum_i m_i/(2R))^p.
$$
The overlap is at least $2\sum_i m_i-R$, hence at least
$R[3-4((7-R)/(2R))^{2/3}]$. Both factors are positive and
increasing for $R\ge3.08$. At $R=77/25$ the result exceeds
$3/25$ by cubing the positive terms.
On the pentagon such overlap is possible even at capacity.
The diagonal code has one word per row and both distance-two
neighbors give confusable suffixes. Overlap alone is insufficient.

## Every prefix length at the same record

The [ordinary puncturing argument](../../2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/RECORD.md#exclusive-pairs-in-every-coordinate)
uses cardinalities. We cannot assume the causal maximizer is a
cardinality record. Instead take a length $n$ maximizer at a
record for slope $\log T-\varepsilon$ and $g=1/3$. For **every**
$1\le d\le n$ set
$$
 r_u=(N(S_u)e^{-M_{n-d}})^p,\qquad R_d=\sum_{|u|=d}r_u .
$$
Here $S_u$ is the suffix set below prefix $u$. Then
$$
 R_d\ge (T^p e^{-p\varepsilon}/2)^d,\qquad
 \sum_{u\in K}r_u\le1
$$
for every clique $K$ of the prefix power. Indeed at each node
the $p$th power of the norm is at most $4^{p-1}=2$ times the
sum of the children's $p$th powers by Hölder. Iterate and use
the record inequality. Prefixes in a clique have disjoint
separated suffix sets whose union is separated, so the second
bound follows by superadditivity. More generally give each word
$uw$ probability $r_u\mu_u(w)/R_d$ using the optimizing suffix
laws. Any family projecting injectively onto separated suffixes
has probability at most $R_d^{-1/p}$. Indeed if it takes fractions
$f_u$ under those laws, the subset inequality gives
$\sum r_u f_u^p\le1$ and Jensen finishes.

Draw a prefix with law $r_u/R_d$. Query all its sites in any
order depending only on previous edge reports. Each step reports
an incident edge. Rotate the least probable conditional symbol to
zero, writing $x$ for its probability. Put prior weight $x$ on
each edge starting at an even symbol and $(1-x)/3-x$ on each
remaining edge, cyclically oriented. Sample proportionally among
the incident edges. The incident mass is $2x$ at zero and
$(1-x)/3$ elsewhere. Ignore null inputs. The conditional
information cost is at most the average divergence to this prior,
$$
 \log 3+h(x)-x\log 6 ,
$$
where $h$ is binary entropy in nats. Each transcript restricts
the prefix to a clique of prior probability at most $1/R_d$.
Thus the posterior divergence from the original prefix law is
at least $\log R_d$. Summing costs by the chain rule and using
concavity yields, for the mean least probability $\bar x$ over
steps and transcripts,
$$
 h(\bar x)-\bar x\log 6\ge \log(T^{3/2}/6)-3\varepsilon/2 .
$$
In particular the expected fraction of steps with full conditional
support is at least the right side divided by $\log(7/6)$,
since the excess cost vanishes at zero and peaks at $1/7$.
This tends to about 4.63 percent under theta equality. It concerns
conditioning on these reports, which reveal less than exact letters.
The prefix laws can vary with $d$. This supplies no consistency
between different depths beyond their common underlying code.

## Comparison with ordinary records on all axes

For an ordinary code of size $M$ in length $n+1$, put
$A=\alpha(C_7^{\boxtimes n})$. The
[earlier matching bound](../../2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/RECORD.md#exclusive-pairs-in-every-coordinate)
gives an additional simultaneous test. For each axis independently
assemble the maximum matchings from each letter to the letter
two steps forward into a partial injection of the code into
itself. Distinct source letters have distinct destination letters.
Every other coordinate moves by at most one. At least $3M-7A$
words have an image. Use the inverse for the negative step.

On **any** rooted tree with nine edges labeled by prescribed
signed axes, at least $19M-63A$ choices of the initial word
admit every prescribed step. Indeed each path map is injective
on its domain. A particular edge loses at most $7A-2M$ starts
that reached its parent. Take the union bound. Distinct nodes
need not have distinct images. This is positive at ordinary
records tending to $T$ since $T>63/19$. Along three successive
positive steps on one axis, the end letters on that axis differ
by six, so some other axis must accumulate displacement of
absolute value at least two. This requirement uses actual
separation of the endpoint words.

The ten-word square in the earlier matching bound has at least
nine images for either axis since $3M-7A=30-21$. In any product
of these squares apply the maps inside the selected factor.
At most a tenth of the words lack each prescribed step, so every
nine-edge tree still admits at least a tenth of all starts.
The product rate is only $\sqrt{10}$. Thus tree existence by
itself cannot distinguish the target rate.

The ordinary records and the causal records may be different.
The first result uses a common law on a distinguished axis.
The second uses counting measure on every axis. A transfer
between their simultaneous constraints remains open.

## Audit of the two-block triangular construction

Choose independent uniform $A,V$ on a separated base $B$ of
length $m$ and use $U=A+\pi(V)$ modulo $q$. The translates by
binary vectors are disjoint because two distinct base words
differ by more than one in some coordinate. Thus $U$ determines
both $A$ and $P=\pi(V)$. The pair $(U,V)$ is separated.
The report $Y=A$ is a legal clique report on $U$, with
$H(U\mid Y)=H(P)$. The exact amount conveyed by later parity is
$$
 R(Y)=\sum_j H(P_j\mid V_{<j})=C(V),\qquad
 H(P)-C(V)=\sum_j I(P_j;V_{<j}\mid P_{<j}).
$$
In particular, injectivity of the **vector** $P$ on a reported
clique does not establish full causal transfer. On the uniform
pentagon base $(i,2i)$ the first letter already determines the
second parity and the first parity does not, as seen at $i=0,4$.
Here $H(P)>C(V)$.

Equality $H(P)=C(V)$ is also sufficient for full transfer for
**every** clique report generated from $U$. Given $P$ and the
report the base $A$ is determined, since one translate is
separated. Also $Y$ and $V$ are conditionally independent given
$P$. The zero-information conditions above give independence of
$V_{<j}$ and the entire remaining parity vector given $P_{<j}$
by the chain rule. Conditioning further on $Y$ preserves it
since $Y$ is a channel of $P$. Therefore
$R(Y)=\sum_j H(P_j\mid P_{<j},Y)=H(P\mid Y)=H(U\mid Y)$.

Even this equality does not force rate at most $b$. For any
separated base of length $m$, prepend $m-1$ letters announcing
the parities of its last $m-1$ letters, using any of the $b$
letters $0,2,\dots,2b-2$ for zero or $1,3,\dots,2b-1$ for one.
Include all such choices. Distinct base words separate already
and the announcements for one base word are mutually separated.
Within each announced parity the choice is uniform independent
of all base information. Hence the announcement prefix leaks
nothing beyond its parity, and after the first base letter all
remaining parities are known. The size is $b^{m-1}|B|$ at
length $2m-1$, giving rates tending to $\sqrt{b\Theta(C_q)}$
using optimal bases. On seven the ten-word square in
[Record](../../2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/RECORD.md)
gives 30 words in three letters. This is a control on an
information assertion, with no improvement of capacity.

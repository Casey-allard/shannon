# B131 · Uniform distance at constant additive deficit

[Harmonic bound](ANNEAL.md) · [Hard-port count and list argument](DISTANCE.md) · [Binary projections](LIFT_ENTROPY.md) · [Finite checks](../checks/pools.py)

B127 fixed the base before taking a random lift. In B129 one intact middle triple already forces a collision supported on at most four base populations. Its relative size tends to zero. The assumption we change is that every incidence must preserve the base partition. We keep the short-range ordering only where the mass allocation needs it.

**Theorem.** There is a sequence of signed five-port maps on $m$ boards, of growing incidence girth, satisfying all of the following for constants $\delta,c>0$ independent of $m$.

* $3a\le\rho m-k<6a$ where $a=\rho-5/3$. The total output deficit is bounded, even before taking roots.
* Every nonzero missed difference uses at least $\delta m$ boards. There are at least $\exp(cm)$ distinct such differences.
* The standard weighted mass $Z$ is $\exp(o(m))$. Every binary-projection clique is subexponential. Every affine Boolean cube inside a clique has **bounded rank**, uniformly over the sequence.

The gap forces some loss. The question is whether the logarithm of the independent density loss is linear or sublinear. A sublinear loss suffices for equality by [the lift](DISTANCE.md#exact-remaining-target).

## Wiring and sizes

Write $r_*=1/a-4$. For growing multiples $l$ of three choose
$$p=l^2,\quad t=3\lceil r_*p/3\rceil+3,\quad m=4p+t,\qquad k=5m/3+p.$$
Then $\rho m-k=a(t-r_*p)$. Use levels $R,U,V,W$ of sizes $2p,p,p,t$.

Split the $p$ U and V positions into $l$ groups of length $l$. Assign long counts $b$ equal to $\lfloor t/l\rfloor$ or its successor so they sum to $t$. For each of the two counts take all groups of that count as sheets of a common length-$l$ cycle. Mark long positions by successive floor increments at slope $b/l$ as in B129. Each V port 3 row at position $i$ takes U port 4 at $i$ and U port 5 at $i+1$ cyclically. Match each socket class independently to the corresponding copies by a uniform permutation. Call these the internal rows. The incidence graph on these rows and U,V consists of cycles with V leaves, with at least $l$ U boards per cycle.

Every other socket class is matched by an independent uniform permutation across its **whole** named population. There is no grouping by sheet. Identical sockets in a row are distinguished. Each port $j=1,2$ uses a single permutation of all $m$ sockets for that port across all triples. R5 uses one permutation of its $2p$ sockets.

| Rows | Populations supplying their ports |
|---|---|
| $m/3$ each for $j=1,2$ | Three sockets for port $j$ from all $m$ boards |
| $2p$ root pairs | R3, R4 |
| $p$ | U3, R5, R5 |
| $t$ | W3, long V4, long V5 |
| $p-t$ | short V4, short V5 |
| $t$ | W4, W5 |

Every whole-population permutation has size at least $\kappa m$ for a fixed $\kappa>0$ since $r_*\in(0,1)$. Initially allow repeats within a row. The girth selection below removes them. Use independent uniform signs.

## Expansion with a uniform constant

Condition on the entire internal graph. For a set of $s$ boards let $h$ count repeated hits among internal rows, summing $d-1$ over rows with $d>0$ selected incidences. Join selected boards through their shared internal rows. Including isolated selected boards, the component count is $j=s-h+z$, where $z\le s/l$ is the number of complete internal cycles present. This follows by counting vertices and edges in the selected incidence graph. The number of such sets with $j$ components is at most
$$\binom mj C^s\le C_1^s(m/s)^j.$$
Choose one root per component and encode each connected set by a tree traversal in the bounded-degree board graph, including a composition of $s$ into sizes. Use $(s/j)^j\le e^s$.

Expose all other selected incidences in a fixed order. For $s\le\delta m$ with $\delta$ small, the conditional probability of hitting an already touched row is at most $C_2s/m$ at each step. At most $5s$ draws have occurred and there are at most three sockets per row. For at most $(4-1/34)s$ distinct rows in total we need at least
$$(1+1/34)s-h=j+s/34-z\ \ge j+s/68$$
further repeats for $l\ge68$. Union bound over their positions and $j$ gives at most $[C_3(s/m)^{1/68}]^s$ for each $s$. Choose constant $\delta$ making the bracket below $1/2$ and split the sum at $\sqrt m$. Failure probability tends to zero.

The [B127 hard-port argument](DISTANCE.md#every-missed-difference-has-linear-support) needs only the root predecessor permutation and the same fan-out bounds. Thus the expansion excludes all nonzero missed differences on at most $\delta m$ boards, simultaneously over signs.

## Why the type arguments survive pooling

Use separate board populations for R,W and each internal position of U,V for each long count. Use separate row populations for each row kind and each internal position as needed. There are $O(l)$ populations. For any fixed finite alphabet the logarithm of type counts and multinomial errors is $O(l\log m)=o(m)$, including small populations.

In the [sign average](ANNEAL.md#exact-sign-average) first fix the magnitude type $q_e$ of each row population of size $n_e$. Each permutation pool $P'$ of sockets then carries a type $\bar q$ mixing its row types by socket counts. A board population of size $n_b$ gets joint law $Q_b$ with marginal types $q_{bi}$. These marginals mix to $\bar q$ across the same pool. Unlike separate permutations, **individual marginals need not equal the pool law**. The multinomial ratio for assigning all board tuples is
$$\frac{\prod_b N(Q_b)}{\prod_{P'}N(\bar q)}$$
with each multinomial taken at its population size. This holds because each arrangement fixes all arrival sequences, independently uniform within pools.

With $P$ the B129 magnitude law, substitute $\mu=B\prod P$. The log contribution up to $o(m)$ is
$$
 -\sum_e n_e D(q_e\Vert P)-\sum_b n_b D(Q_b\Vert\mu)
 +\sum_{P'} |P'|D(\bar q\Vert P).
$$
Every pool draws from a single row population (including repeated sockets), so $\bar q=q_e$. Within each pool the limiting allocation $s_i$ in B129 is constant, including U3 and the global first two ports. The [five norm inequalities](NORM.md) and convexity charge at least $(1-s_i)|P'|D(\bar q\Vert P)$ against the board divergence. Each row's shares sum to $1+O(1/l)$ because $b/l=r_*+O(1/l)$ in the internal cycles. The remaining exponent is $O(m/l)+o(m)$. Hence $\log\mathbb E Z=o(m)$, and Markov gives $\log Z=o(m)$ with high probability.

For the two [B126](LIFT_ENTROPY.md) and [B127](DISTANCE.md) label counts run permutations in the forward direction, from boards to rows. Each pool has source label law $\bar P$. If row slot marginals have different laws $P_j$, their weighted average within a pool is $\bar P$. The permutation cost includes the pool entropy minus the sum of slot entropies, as well as each row's entropy deficit. The former is nonnegative by concavity.

For binary projections the row deficit pays a weighted conditional entropy $w_i(X)H(B|X)$ at each slot up to bounded metadata, with directions $X$ and bits $B$ as in B126. To justify pooling, subtract that charge from the slot entropy. The remainder $H(X)+\sum_x P(x)(1-w_i(x))H(B|X=x)$ is concave, so pooling still pays the charge on $\bar P$. The charge is itself concave and covers the average source charge. Weights depend only on port and direction. The board count therefore cancels as in B126. For each fixed tuple length $d$ the log expected count is at most $Cm+o_d(m)$ with $C$ independent of $d$. Taking $d$ slowly to infinity gives the subexponential clique conclusion for every signing.

For vertical vectors of fixed length $d$, with at most $m/d$ exceptional outputs, the same row metadata bound pays at least a third of each pool entropy up to $O(m)$ total, independently of $d$. Ports 3,4,5 thus cover all board arrangement entropy by concavity. The two global pools additionally pay $2mH(Y)/3$ for the **global** vertical label law. Hence with high probability $H(Y)\le C_0$ for an absolute constant, without the $\log M$ term of B127. Choose fixed $d$ with $C_0/\log d<\delta/4$. The [list proof](DISTANCE.md#the-list-bound-and-the-cube-consequence) now gives uniform observation radius, list size and affine cube rank.

## Girth and the actual number of collisions

For each fixed girth threshold $g$, eventually the internal graph has no cycle of length at most $2g$. The expected number of cycles of length at most $g$ is bounded uniformly. From each starting vertex expose a bounded neighborhood, following internal paths freely. A cycle requires a fresh global permutation match within bounded internal distance of an exposed vertex, probability $O_g(1/m)$ per draw. Hence at least half the wirings have at most a constant $B_g$ short cycles. Count parallel edges as cycles of length two.

For each such wiring with a short cycle choose a global edge on it by a fixed rule. Swap its match with another in the same pool, far from both endpoints (distance above $2g$) and on no short cycle. There are $\Omega_g(m)$ choices. This strictly reduces the count. A new short cycle using only one swapped edge violates distance, and one using both would need a short alternative path at the clean edge or between the distant neighborhoods. There are $O_g(m)$ inverse choices since the endpoints of the removed bad edge remain joined by a path of length below $g$ and degrees are bounded. Counting switchings inductively for $1,\ldots,B_g$ shows positive probability bounded away from zero for no short cycles. This intersects the high probability events above. Diagonalize in $g$.

Finally the constant Fourier contribution gives $Z\ge T^{\rho m-k}\ge T^{3a}>1$ for all signs. The largest nonzero board weight $\gamma=\max_{d\ne0}K(d)$ is strictly below one, since the Fourier support contains zero and both coordinate vectors. Every nonzero missed difference contributes at most $\gamma^{\delta m}$. Their number is at least $(T^{3a}-1)\gamma^{-\delta m}$. This also holds for every signing on the selected wiring. It rules out a subexponential raw list on this sequence even though weighted mass is subexponential. It does not price simultaneous repair.

# Hidden library choices and narrow communication cuts

**Written argument for review. No new unrestricted rate.** Two tests for a proposed equality construction follow. The first concerns partial words. The second applies to actual codes in any coordinate order, even if the transition rule changes at every step.

## Information a library switch has to convey

[Stage 39, T3-5](../../../05_exact_theta_stages/stage39_residual_frontier/phase1_targets/T3_ANALYTIC_RATE_PRIMAL_AND_CEILINGS.md) assumes one block alphabet. Allow message-dependent changes. In a finite separated family of partial words let $K\ge1$ count occupied blocks and define $r$ by $\sum_m r^{-K(m)}=1$. Sample message $M$ with those probabilities. Read blocks once in any order chosen from previously emitted outputs $h$. At an occupied site ($F=1$), the letter $x$ belongs to a library $S$ selected from the message and history. Each possible library has a fractional clique cover $w_S$ of total cost $B$ in the common block graph. Send a clique $Y\ni x$ with probability $w_S(Y)/d_S(x)$, where $d_S(x)=\sum_{Y\ni x}w_S(Y)\ge1$. At a star send the occupied-output mixture conditional on $h$, using any fixed law if occupancy is impossible. This hides $F$ given $h$. A complete transcript determines the message because separating letters cannot belong to a common clique.

For fixed $S,h,F=1$ the mean relative entropy of the message-dependent output law to $w_S/B$ is $\log B-\mathbb E\log d_S(x)$. Subtracting the divergence of the output mixture to the same reference gives the conditional mutual information. With $p(h)=\Pr(F=1\mid h)$, the entropy chain rule thus gives
$$
 \mathbb E K\,\log(r/B)
 \le \sum_i\mathbb E_h\big[p(h)\, I(S;Y\mid h,F=1)\big].
$$
Zero-probability branches contribute zero. The sum is over observation steps. In particular if the library is recoverable from earlier outputs at occupied sites except for $b$ steps each with at most $L$ library choices, the excess is at most $b\log L$. This holds for any hidden nonlinear mechanism satisfying that recoverability condition. [TRACE](TRACE.md) treats loops using simultaneous transcript weights.

For the [cost-372 cover](../checks/cover.py) and copies under block automorphisms, a sequence approaching $T=\vartheta(C_7)$ per letter must convey at least $5\log T-\log372\simeq0.07741558$ nats per occupied block by hidden switches in **every** reveal order. Passing this test alone gives no construction. At $C_5$ the five-word diagonal on two letters has cover cost 5 and needs no switch.

## Most cuts of a theta-rate code must have unbounded width

**Claim.** Fix $W<\infty$ and $\delta>0$. For all sufficiently large $n$, any independent code $C\subset C_7^{\boxtimes n}$ with a coordinate order having at least $\delta n$ cuts with at most $W$ distinct nonempty continuation sets has
$$
 |C|\le T^n e^{-\epsilon(W,\delta)n}
$$
for some $\epsilon(W,\delta)>0$. At each cut, prefixes are identified exactly when the sets of possible suffixes agree. Hence this applies also to bounded nondeterministic trellis width or bounded rectangle cover number of the code indicator at a positive density of cuts, replacing $W$ by $2^W$. Each row is a union of the suffix sets belonging to its active states or rectangles. A rank-$W$ flattening over any field likewise has at most $2^W$ binary rows, by restriction to pivot columns.

The [stationary encoder argument](../../../05_exact_theta_stages/stage26_theta_c7/primal/cycle3_feedback/README.md) and [single-matrix barrier](../../../../ShannonC7/NonPerronBarrier.lean) by themselves do not bound [nonperiodic switching](../../2026-12-23_move6b-s4-gc5-and-qh-switching/README.md). The premise changed from [K-09](../../../07_mechanism_campaigns/c7_discovery_lab/KILL_LOG.md) is that rank measures the representation of **the actual independent family** across cuts. No rank bound on the whole confusability matrix is used. The argument combines a theta-body norm, lossless nonnegative matrix products and a return to an algebraic set. Compare [Ahmadi and Jungers, Theorem 6](https://arxiv.org/abs/1504.03761). The proof below does not assume an equation for the entire norm sphere avoiding the origin.

### 1. A contractive matrix at each step

Keep only the selected cuts and both endpoints. States are nonempty continuation sets. At each cut form the graph $H$ joining distinct states admitting a pair of confusable prefixes. At the next cut call the graph $J$ and the intervening length $d$. Each possible emitted block $b$ from state $i$ leads to a unique state $j$. Distinct triples $(i,b,j)$ form an independent set in
$H\boxtimes C_7^{\boxtimes d}\boxtimes\overline J$.
Indeed, use a common prefix or witnessing close prefixes for equal or adjacent sources. If outputs are confusable, distinct triples then give distinct confusable extended prefixes. These cannot have the same continuation state, since appending a common suffix would violate independence. Thus their targets are adjacent in $J$.

At a graph $H$ use as positive unit ball the vectors $x_i=|\langle c,a_i\rangle|^2$ for unit real vectors with $a_i\perp a_j$ on distinct nonedges of $H$. This is a compact convex down-set containing the simplex. One may equivalently require vectors $v_i$ with $\langle c,v_i\rangle=\|v_i\|^2=x_i$ by projection and normalization, using fresh orthogonal directions at zero. The Gram conditions in this form are linear and positive semidefinite. Downward closure follows by rotating each $a_i$ into a fresh direction. Hence the gauge applied to coordinatewise absolute values is a monotone norm, with semialgebraic sphere by real quantifier elimination.

Write $M_{ji}=T^{-d}\#\{b:(i,b,j)\text{ allowed}\}$. This map contracts the source norm into the target norm. Tensor $a_i$ with the Lovász representation of $b$ having squared handle overlap $T^{-d}$. At each target the tensors are orthonormal and the spans for nonadjacent targets are orthogonal. Projecting the product handle onto each span realizes $Mx$. Absolute monotonicity covers signed inputs. Endpoint norms are absolute value and the whole product is $|C|T^{-n}$. The same contraction holds for any sequence of valid triples with matched graphs.

### 2. A hypothetical equality sequence gives stationary exact transport

Suppose the claim fails along lengths with log deficit $o(n)$. At every step normalize the current nonnegative unit vector after applying $M$. The nonnegative losses $-\log\|Mx\|$ sum to $o(n)$. View the resulting path from a uniformly random step. Its number of steps is at least $\delta n$ and the average $d$ is at most $1/\delta$. Hence step labels are tight, since for bounded $d,W$ there are only finitely many possibilities. The vectors range over compact sets. Subsequence limits of the finite windows give a stationary bi-infinite process, with endpoint errors vanishing. Almost surely
$$x_{t+1}=M_t x_t,\qquad \|x_t\|_{H_t}=1.$$
Indeed a random step has loss tending to zero in probability. This is why unbounded gaps between selected cuts are allowed.

Fix the resulting stationary law of graphs and matrices. Among stationary lifts by diagonal zero-one masks $D_t$ and nonnegative unit vectors $x_t=D_tx_t$ satisfying
$$
 x_{t+1}=A_t x_t,\qquad A_t=D_{t+1}M_tD_t
$$
minimize the mean number of marked vertices $\mathbb E\operatorname{tr}D_t$. The all-ones masks are feasible. A minimum exists by tightness with fixed base law, compact fibers, closed constraints and continuity of the bounded mark count. Each $A_t$ still contracts. Almost surely the marks equal the support, since extra marks could be removed equivariantly.

We can further attach a stationary nonnegative dual unit trajectory $y_t=A_t^Ty_{t+1}$ with $y_t^Tx_t=1$. On a finite interval choose a nonnegative norming vector at the right endpoint and pull it back by the contractions. Every pullback still pairs to one. Take a window limit viewed from a uniform time as above, using intervals sampled from the stationary primal law. The endpoint choice can be made measurably, for example by minimizing Euclidean norm among nonnegative norming vectors (a unique semialgebraic choice).

In fact $y_t$ is positive on every mark almost surely. Reduce the marks to its support and project $x_t$ accordingly. The new primal norm is still one by pairing. On the new target support the matrix still propagates exactly since a zero component of $A_t^Ty_{t+1}$ receives no contribution from that support. A strict reduction with positive probability would contradict minimality.

### 3. Recurrence forces a rank-one limit

Use positive entries of $A_t$ as directed edges from marked sources to marked targets. Every mark has a predecessor and successor by positivity of the two trajectories. At time $t$ join two marks when they have a common descendant at any finite later time. Take connected components. Every component at $t+1$ has predecessors from a single component at $t$, by tracing each common descendant back one step. The map onto time-$t$ components is surjective, so the count is nondecreasing and by stationarity constant almost surely. Thus edges follow a bijection of components through time.

If there are multiple components with positive probability, pick a uniformly random component at time zero and follow it in both directions. This selection is stationary by bijectivity. Restrict $x_t$ to this component. Its strictly positive norm cannot increase under propagation and therefore is constant in time by stationarity. Dividing by that norm produces a stationary unit trajectory on fewer marks, a contradiction. Consequently there is just one component.

For $s<t$ put $P_{t,s}=A_{t-1}\cdots A_s$. On the marked indices
$$
 L_{ji}=y_{t,j}(P_{t,s})_{ji}x_{s,i}
$$
is a coupling of the positive probability vectors $\pi_s=x_s\odot y_s$ and $\pi_t=x_t\odot y_t$, with $\odot$ denoting entrywise product. Conditional averaging of a function $f$ from source to target is
$$
 f\longmapsto \operatorname{diag}(x_t)^{-1}P_{t,s}\operatorname{diag}(x_s)f
$$
on these indices. It composes across windows and contracts the respective mean-zero $L^2$ spaces. It contracts strictly whenever the source common-descendant graph through time $t$ is connected. Equality in conditional Jensen would force $f$ constant on the predecessors of each target and hence constant everywhere. A singleton source has zero mean-zero space.

Almost surely some finite window starting at time zero has this connectivity, since there are finitely many marks and every path can be continued. Thus a countable union over finite lengths and rational contraction factors below one covers almost all trajectories. Poincaré recurrence applied to each event gives infinitely many disjoint windows with a common strict contraction factor along almost every trajectory. The composed mean-zero norm tends to zero. Along returns to the same graph and marks with $x_t,y_t\to x_0,y_0$ the weights are bounded away from zero on the marks. Testing on coordinate indicators gives
$$P_{t,0}\longrightarrow x_0y_0^T.$$
Off the marks both sides vanish.

### 4. An algebraic return cannot contract to zero

For every unit $x$, among the finitely many polynomials in a semialgebraic description of its norm sphere, some $p$ satisfies $p(x)=0$ with $p(sx)$ not identically zero in $s$. Otherwise the description would be unchanged on a ray interval around $x$. Choose a positive-probability event fixing graph, marks and such a polynomial. Among real algebraic sets $V$ containing $x_0$ on a positive-probability part of this event, choose one minimal by inclusion using the descending chain condition. Restrict the event to $x_0\in V$. Then $p$ vanishes on $V$, and the starting vectors in any positive-probability subevent are Zariski dense in $V$.

For any particular finite return word of masked matrices between occurrences of this event with positive probability, its product $P$ satisfies $PV\subseteq V$. Indeed $V\cap P^{-1}V$ still qualifies in the minimality argument. The words are countable, so null return words may be excluded simultaneously. Choose a typical path starting in the event, returning to it with $x_t,y_t\to x_0,y_0$ by recurrence on a countable neighborhood basis. By the rank-one limit and closedness,
$$ x_0 y_0^T V\subseteq V.$$
Consequently $y_0^T z$ for $z\in V$ belongs to the finite real root set of $p(sx_0)$.

Choose a long finite return with product $P$ strictly positive on the marked square, possible by the same limit. Then $y_0^TP^k x_0$ stays positive and in that finite set for every $k\ge1$. Thus $\rho(P)\ge1$ and contraction forces equality. But $T^dP$ is a nonnegative integer matrix for the positive total physical length $d$ of this return. Its Perron root would be $T^d$. The conjugate $7\cos(5\pi/7)/(1+\cos(5\pi/7))$ of $T$ has larger modulus, so the characteristic polynomial would also have a root of modulus larger than its spectral radius. This contradiction proves the claim.

## Consequences and controls

The result excludes any fixed width even with nonperiodic controls, arbitrary block labels and unbounded distances between selected cuts of positive density. It supplies no uniform $\epsilon$ as width increases. For a cyclic trellis of bounded width, remember the initial state as well as the current one to apply the continuation-set argument. For a construction targeting equality, unresolved information must grow across almost every cut in **every** coordinate order. Fixed boundary labels cannot carry it. The argument makes no claim that large memory suffices.

On $C_5$ the conjugate of $\sqrt5$ has equal modulus. Repeating the diagonal or the nonlinear keyed 25-word fourth power attains theta with bounded width, consistently. On $G_{27}$ the arithmetic obstruction is absent for integer theta 9, while the independent Haemers bound 7 already gives a gap. No new multiplicative graph functional is asserted, so the W32.3 complement tradeoff is unchanged.

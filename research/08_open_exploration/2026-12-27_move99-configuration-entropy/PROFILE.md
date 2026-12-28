# How many codes are there at a prescribed rate?

[The first counting proof](COUNTING.md) was one-sided. We now give an exact variational formula for the asymptotic count. B7's single-letter Shannon inequalities lose track of which pairs are confusable. Here the probability of confusability is measured on a common law on actual words of arbitrary finite length. In contrast to the [Move 96 collision cap](../2026-12-27_move96-tilted-activity/README.md#3-how-much-does-the-collision-cap-cost), it is the Shannon entropy of the law whose excess we optimize, including above the target rate. This is an internal derivation. No literature priority is claimed.

## The formula

For any finite simple graph $G$ with $v$ vertices and $P=\log\Theta(G)>0$, let $N_n(m)$ be the number of independent $m$-sets in $G^{\boxtimes n}$. Write $x\sim y$ for **closed** confusability (including equality). Use natural logs. For a law $p$ on words of length $d$ let
$$
E(p)=\sum_{x\sim y}p(x)p(y),\qquad e(p)=-\log E(p).
$$
The sum counts ordered pairs. Define for $0<a<P$
$$
U(a)=\sup_{d,p:\ e(p)>da}\frac{H(p)}{d}.
$$
For **every** integer sequence $\log m_n/n\to a$,
$$
\boxed{\displaystyle
\lim_{n\to\infty}\frac{\log N_n(m_n)}{n m_n}=U(a)-a.}
$$
The supremum over blocks matters. Even the range $a<P$ involves the actual capacity. At $P$ define the endpoint count $C(G)$ as the supremum, over feasible size sequences of rate $P$, of the limsup of the same normalized log count. Then
$$
\boxed{C(G)=U(P^-)-P.}
$$
There is a size sequence achieving this as a limit. The formula does **not** require that sequence to consist of exact maxima.

## Proof

Products add both $H$ and $e$. Independent sets give laws of $e/d$ arbitrarily close to $P$. Conversely $e(p)\le\log\alpha(G^{\boxtimes d})$: on an edge, transferring the combined mass to one endpoint or the other makes the energy affine in the split because the diagonal and both cross entries are one. Keep a non-increasing endpoint and repeat to obtain independent support, where Cauchy–Schwarz applies. Thus $P=\sup e(p)/d$. Time sharing gives concavity of $U$: concatenate copies of two laws in length proportions tending to the desired weights. The strict inequalities leave room for rounding. This finite bounded concave function is continuous on the open interval.

**Lower bound.** Take any fixed law with $e(p)/d>a$. Approximate by a rational law retaining strict slack. Use as vertices the words formed from $k$ blocks of length $d$ with exact empirical law $p$, padding the remaining coordinates by a fixed word. Choose $k$ the largest multiple of a common denominator with $kd\le n$. The type class $S$ has $\log |S|=kH(p)+O(\log k)$ by the multinomial formula. Under iid sampling the type event has probability at least inverse polynomial in $k$. Conditional on the type, the distribution is uniform. Two independent draws conditioned on their respective types are confusable with probability at most $\operatorname{poly}(k)e^{-ke(p)}$. All closed degrees within $S$ are equal by block permutations. Thus each selected word forbids at most this fraction of $S$, and $m_n$ times that fraction tends to zero. Greedy selection in order followed by division by $m_n!$ gives at least
$$
\frac{[(1-o(1))|S|]^{m_n}}{m_n!}
$$
sets. Take limits and the supremum. The strict rate slack is available at every interior point.

**Upper bound.** Fix $0<a'<a$. In any candidate set $W$ of size greater than $\exp(nU(a'))$, the uniform law has closed confusability at least $e^{-na'}$ by definition. Some vertex has closed degree at least $|W|e^{-na'}$. Repeatedly choose a maximum-degree vertex with fixed ties. If in the target code, record it and delete its closed neighborhood. Otherwise delete just that vertex. Stop at the size threshold. At most $O(n e^{na'})$ vertices can be recorded by multiplicative shrinkage. The record reconstructs the residual set and together they contain the entire target. Recording the identities costs $o(m_n)$ nats. The residual choices cost at most
$$
\log\binom{\lfloor e^{nU(a')}\rfloor+O(ne^{na'})}{m_n}
\le n m_n\big(U(a')-a+o(1)\big).
$$
Take $a'\uparrow a$. This also gives the upper bound at $P$ by a left limit. For the reverse endpoint inequality take rates $a_j\uparrow P$ and use the interior formula at sizes $\lfloor e^{n a_j}\rfloor$ for all sufficiently large $n$ at each fixed $j$, switching at increasing thresholds so the errors go to zero.

## An equivalent test using regular induced graphs

The largest possible limsup of $\log |S_n|/n$ over nonempty induced sets satisfying
$$
\frac1n\log\frac{|S_n|}{D_n}\to P,\qquad D_n=\max_{x\in S_n}|\{y\in S_n:x\sim y\}|
$$
is exactly $P+C(G)$. Uniform laws give the upper bound. The type classes in the lower proof followed by the same diagonal selection give equality, even requiring regular induced graphs. The ratio cannot exceed the independence number by greedy deletion. The locations of the sets and their internal degrees both matter.

For a graph with a real PSD matrix $K$ of diagonal one, zeros on distinct nonconfusable pairs, $K\succeq J/\exp(P)$ and $|K_{xy}|<1$ for all $x\ne y$, we have $C(G)=0$. Indeed a set of size at least $e^{n(P+\epsilon)}$ has total tensor weight at least $|S|^2 e^{-nP}$. Distances up to $\delta n$ contribute at most $|S|\exp(n(h(\delta)+\delta\log(v-1)+o(1)))$ in absolute value. Choose $\delta$ making the exponent smaller than $\epsilon$. Longer confusable pairs have absolute weight at most $c^{\delta n}$ for some $0<c<1$. This forces $|S|/D_n\le 2e^{nP}c^{\delta n}$, contradicting the displayed rate on that subsequence.

For $C_7$, if $P=\log T$, the physical kernel $I+uA$ meets this test. Consequently $C(C_7)>0$ would imply strictness. The same implication holds for an excess-entropy construction with confusability exponent tending to the actual capacity from below. An excess law at a fixed smaller rate is insufficient. The optimal pentagon has zero endpoint count, including when nonlinear keyed pentagon examples are allowed. The argument uses no complement-sacrifice claim and no identification of the Haemers graph's theta with capacity.

## How the partition test can use this

Write $z=\log T-a$ on the heptagon. The [uniform counting bound](SPLITTING.md#counting-at-a-prescribed-deficit) now bounds $U(a)-a$ by
$$
z+f(\min(z/b,v_*)),\qquad f(x)=h(x)+x\log(2u),\quad b=-\log u,\quad v_*=\frac{2u}{1+2u}.
$$
This bound concerns whole laws, with no energy-minimizer assumption. A better upper estimate uniform near $\log T$ sharpens the cost of each partition in M99.10. The next [mask-graph test](MASKS.md) asks whether saturating that kind of entropy estimate is detectable in a finite alphabet of allowed movements.

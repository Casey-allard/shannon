# Four notes miss the Lovász bound. Five suffice.

[Overlapping laws](WINDOW_LAWS.md) · [Diamond](DIAMOND.md) · [G104](../G104.md#adjudication)

The [Stage 8 slice obstruction](../../../02_discovery_stages/stage8/ub1_spatial_fiber/REPORT.md) allows adjacent slices. Here require the same joint moments on overlaps, including nonconfusable pairs. No global probability law is assumed.

For each product of arcs of at most $w$ consecutive letters on the seven-cycle, assign a probability law on separated subsets of that box. Require agreement on all intersections. Let $M$ be the sum of single-word inclusion probabilities on the torus and $L_w(n)$ its maximum. Genuine codes give compatible point masses. By compactness the maximum exists. For $n\ge1$,
$$
 A_n\le L_5(n)\le T^n\left(1-\frac{1-s^{-n}}4(u/4)^{2n}\right)
 <T^n< L_4(n)=(7/2)^n .
$$
Here $s=7/T=1+2u$ as in CLUES. For width four average the bound of one word per product of edges. The unthinned alternating tree in WINDOW_LAWS attains equality since each leaf has inclusion probability $2^{-n}$.

## Five-note wave energy

Write $q=\cos(\pi/7)$, $c_j=\cos(2\pi j/7)$, $u=1/(2q)$ and
$$
 D=1/[q(1+q)(q+c_1)(q+c_2)].
$$
On the seven frequencies the multiplier of $K$ is $1+c/q$ and that of $B=K^2/s$ is $(1+c/q)^2/s$. Their difference is
$$
 D(c+q)^2(1-c)\big[(2q-3/2)+(1-c)\big].
$$
At $1,-q$ both sides vanish. At $c_1,c_2$ use $c_1+c_2=q-1/2$ from summing seventh roots. The bracket has positive constant term in $1-c$.

Thus $K$ is a sum of translated outer products. With $k$ the row of $K$, use $k/\sqrt s$ for $B$. Write $\Delta$ for forward difference and take the remaining rows
$$
 q\sqrt{D(2q-3/2)/2}\ \Delta k,\qquad (q\sqrt D/2)\ \Delta^2 k .
$$
Differencing multiplies squared magnitude by $2(1-c)$. The three supports have lengths three, four and five.

## Local positivity and exact membership

Assemble the matrix $P_{xy}$ of pair inclusion probabilities. Every pair fits into a product of four-letter arcs by diameter three. Overlaps give a well-defined matrix positive semidefinite on each five-box by the second moment interpretation. Tensor expansion gives
$$
 M=\langle P,K^{\otimes n}\rangle
 \ge\langle P,B^{\otimes n}\rangle
 =s^{-n}\sum_z\mathbb E F_z^2,
 \qquad F_z=\sum_{x\text{ retained in the triple box at }z}\prod_i K(z_i-x_i).
$$
The first equality uses vanishing on confusable distinct pairs. Every omitted term is a quadratic form on one five-box. Only pair consistency, local positivity and actual triple-box packing are needed. With uniform $z$, $\mathbb E F_z=M/T^n=\mu$, hence $\mathbb E(F_z-1)^2\le1-\mu$.

For a realized triple box write $F_z=f(u)=\sum_j m_j u^j$. Fix the sign on a noncentral coordinate and allow both signs on a central coordinate. Distinct words give disjoint faces by separation, hence $\sum_j m_j2^{-j}\le1$. If the center is absent, $m_0=0$ and $f(u)\ne1$ by DIAMOND. The conjugates $u',u''$ from $X^3-2X^2-X+1$ satisfy $u'>2$, $u''<-1/2$, $|u'u''|=1/u$. The nonzero integer norm of $f(u)-1$ has absolute value at least one. By the face bound $|f(u')-1|\le(2u')^n$ and $|f(u'')-1|\le2(2|u''|)^n$. Thus $|f(u)-1|\ge(u/4)^n/2$. The probability of absence is $1-M/7^n\ge1-s^{-n}$. This proves the displayed bound. The algebra and conjugate estimate were independently checked. No uniform exponential loss follows.

## Why width five changes the first slice test

Any three letters fit in five consecutive positions because one cyclic gap is at least three. For a fixed remaining box extend the first axis using successive triples $\{0,i,i+1\}$ for $i=1,\ldots,5$. Draw the first triple of slices, then use the prescribed conditional law of the next slice given the two common slices. Every cycle edge is covered, so every draw is separated on the extended domain. This proves $L_5(1)=3$, also bounding the expected count over one axis times any fixed clique box by three. This gluing need not preserve nonedge correlations or commute with restricting the other axes. Iteration would require a separate argument.

The pentagon has exact false positives in DIAMOND and width four already permits disconnected overlaps there. The argument is heptagon specific and gives no exclusion for keyed pentagons, W32.3 or the Haemers graph.

The numbers $L_5(n)$ are supermultiplicative by taking independent local packings and their Cartesian product. A strict improvement at one length cannot bound the limiting root from above. A uniform upper root below $T$ would apply to arbitrary codes. A local construction at root $T$ would instead test the limitation of these laws, leaving global extension open.

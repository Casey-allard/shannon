# The largest possible shared surface and the rate with none

An independent code $I\subset\mathbb Z_7^n$ gives disjoint cubes of side two. Write $W=I+\{0,1\}^n$ for their occupied unit cells, $P(W)$ for the number of exposed unit facets and $F(I)$ for facets shared by two different message cubes. Count each shared unit facet once in $F$. The summed surface of the individual cubes is $n|W|$, so the fraction of that surface shared with a second message is

$$\rho(I)=\frac{2F(I)}{n|W|}=1-\frac{P(W)}{n|W|}.$$

**The sharp upper bound is $\rho\le2/3$ in every dimension.** Fix an axis and intersect the occupied cells with a line of seven cells parallel to that axis. Each message reaching the line covers two consecutive cells. The resulting pairs are disjoint. Therefore every nonempty line has two, four or six occupied cells. It has at least two exposed endpoints, which is at least one third of its occupied cell count. Sum over all lines and axes to obtain $P(W)\ge n|W|/3$. Equality occurs for $I=\{0,2,4\}^n$. Its occupied region is $\{0,1,2,3,4,5\}^n$, and every nonempty line contains six cells with exactly two exposed endpoints. This optimally efficient coating has message rate $3$, already below the ten-word square's rate $\sqrt{10}$.

The same bound holds while the centers move continuously on the physical torus. On almost every axis-parallel line, the selected intervals of length two have disjoint interiors. Their total length is at most six, and every nonempty union has at least two exposed endpoints. Integrating the endpoint counts over transverse coordinates gives the exterior surface area perpendicular to that axis. Lines contained in a face boundary have measure zero. This argument covers partial face contacts between cubes with arbitrary real transverse offsets.

The graph Dirichlet energy $\sum_{\{u,v\}\text{ axis edge}}(\mathbf1_W(u)-\mathbf1_W(v))^2$ equals $P(W)$. Under block concatenation, if $J$ occupies $V$ in dimension $m$,

$$P(W\times V)=|V|P(W)+|W|P(V),\qquad
\rho(I\times J)=\frac{n\rho(I)+m\rho(J)}{n+m}.$$

The first identity follows by sorting each exposed facet according to the coordinate it crosses. It explains why taking powers cannot resolve the discrepancy between optimal coating and highest message rate.

**The capacity is unchanged even when every positive-area shared interface is forbidden.** Take any physical code of size $M\ge2$ in dimension $d$ and label its messages by $\mathbb Z/M\mathbb Z$. Form all concatenations of $t\ge2$ messages whose labels sum to zero. There are $M^{t-1}$ choices. Any two different concatenations differ in at least two blocks. Thus in at least two physical coordinates their center distance is at least two. A shared positive-area facet would require that one coordinate separates the interiors while all remaining coordinates overlap in intervals of positive length. Hence $F=0$ for the new code. Its rate tends to $M^{1/d}$ as $t\to\infty$. Taking the supremum over the base codes proves the claim.

The same comparison holds for an occupancy-weighted, pointed boundary observation. A uniformly chosen occupied cell exits in one uniformly random signed axis step with probability $P(W)/(2n|W|)=(1-\rho)/2$. Its attainable minimum $1/6$ already occurs at rate three. Its maximum $1/2$ is compatible with sequences attaining the full capacity rate. A converse needs information beyond this first boundary measurement, such as joint behavior of sections on extensive coordinate sets. [Rooted sections under coordinate erasure](../cycle3_deformation/ROBUST_SECTIONS.md)

The Young–Laplace equation relates pressure difference to mean curvature for a movable fluid interface of fixed surface tension. Zero pressure difference gives zero mean curvature, and a flat separating film is the symmetric double-bubble example. The physical message cubes have fixed shape and allowed centers, and their faces are already flat wherever they meet. The surface law here follows from those boundary and product constraints. It does not assume that message footprints satisfy a fluid equilibrium equation. [Double-bubble theorem](https://annals.math.princeton.edu/2002/155-2/p04)

# Constructing correlated quotient supports

The target is $t=T^3/7$. [Move 98](../../2026-12-27_move98-quotient-fibers/FIBERS.md) describes all lifts. B56 used shared checks and controlled products. We allow **a different check space at each vertex**. The [random sample exclusion](RANDOM_LIFT.md) motivates designing supports and checks together.

## Construction in edge coordinates

On $S\subset Q^n$ put an edge between distinct confusable words with oriented shift $s_{xy}=\nu(y-x)\in\mathbb F_7^n$. Assign each edge a linear functional $h_e$ with $h_e(s_{xy})\ne0$. Measure the cost at $x$ by the dimension $r_x$ of the span $V_x$ of its incident functionals. No edge of shift zero is permitted. Then
$$
 A_{3n}\ \ge\ \sum_{x\in S} 7^{n-r_x}. \tag{1}
$$
Take the whole fiber $V_x^\perp$ over $x$. The common functional separates the shifted fibers. Equivalently, given the spaces first, an edge works exactly if
$$
 s_{xy}\notin V_x^\perp+V_y^\perp
 \quad\Longleftrightarrow\quad \exists h\in V_x\cap V_y:\ h(s_{xy})\ne0 .
$$
This proves the converse for homogeneous linear fibers. Testing the endpoints separately loses the intersection. For example the two different coordinate normals each see $(1,1)$ but their kernels sum to the full space.

If affine fibers of codimension at most $r$ work, a common parameter belongs to fibers on at least $7^{-r}|S|$ words by averaging. Translate these fibers by that parameter. Thus for $r=o(n)$ the homogeneous criterion is equivalent at exponential scale for this class. Uncovered edges of maximum degree $e^{o(n)}$ are harmless after selecting a largest color class of the uncovered graph.

**Direct target.** Construct supports of size $t^{n-o(n)}$ with maximum cost $o(n)$, or attain $\sum_x 7^{-r_x}=t^{n-o(n)}$ by a cost distribution. Either would prove $\Theta(C_7)=T$ by (1). A failure for linear fibers cannot imply strictness. At positive linear codimension charge any affine translation loss.

## Three necessary controls

1. **Transitive supports.** If the incident shift sets are identical at every vertex, one vertex's space supplies all required checks globally. This applies to affine quotient subspaces by translation. Restricting to a largest part gives the same conclusion at rate level for a subexponential union of such supports.
2. **Products.** In a Cartesian product with $m$ conflicting factors, choose a conflicting pair in each and fix one origin endpoint per pair. Let $s_j$ be their shifts extended by zero. At the origin, a basis of $V_x$ applied to $\sum z_j s_j$ cannot vanish for any nonzero Boolean vector $z$, since all those neighbors occur. The product over the basis of $1-h(\sum z_j s_j)^6$ is the indicator of zero on the cube. Its multilinear representative has degree $m$ by inclusion-exclusion. Hence $6r_x\ge m$. Even one-sided checks cannot pay sublinear rank for independent repetition of a conflicting template.
3. **Fixed rank and shared checks.** Let $L_j(n)$ be the largest fractional chromatic number of an induced quotient support where a common $j$-dimensional dual space detects every edge. Let $b(r,j)$ count the $j$-subspaces of an $r$-space. For $r\le n$, any support satisfying the local criterion with $r_x\le r$ has
$$
 \chi_f(G[S])\le\prod_{j=1}^{r} L_j(n)^{b(r,j)}.
$$
Process $j=r,r-1,\ldots,1$. At each step all surviving edges have intersection dimension at most $j$. For every $j$-space $W$ take the surviving vertices with $V_x\supseteq W$. Every edge inside has intersection **equal** to $W$ and is detected by it. Independently for each $W$ sample an independent subset of this group with inclusion probability at least $1/L_j(n)$ at each vertex via a normalized fractional coloring. Keep vertices surviving every group to which they belong. Each belongs to at most $b(r,j)$ groups and all edges of intersection dimension $j$ disappear. Multiplying conditional survival probabilities gives a distribution on independent sets proving the bound.

Thus switching among bounded-rank spaces cannot produce exponential extraction loss unless some shared bounded rank already permits it. This does not replace a switched support by a large shared-check support in the exponential-loss case. For growing rank the displayed estimate may be useless.

## First design question

Can sublinear spaces at individual words be chosen so all but a graph of subexponential degree of the **edge intersections** work on a structured support of target size? A rank estimate for each star is only the first half. Test the intersection on the same edges and count all surviving vertices. If shared labels can always be recovered at negligible rate loss, concentrate on shared checks. The product, transitive and diffuse cases above cannot give evidence for a gain from switching. This uses no comparison between graph invariants on different graphs.

## The first case where checks can vary along a connected support

Fix a nonzero first functional $h$, and allow each vertex a space of dimension at most two containing $h$. On $S$ keep just the edges with $h(s_{xy})=0$ to form $G_h$. For every component $D$ let
$$
 \mathcal B_D=\{b\in(\mathbb F_7^n)^*: b(s_{xy})\ne0\text{ for every edge of }D\}.
$$
A singleton has no restrictions. Admissible vertex spaces exist **if and only if** every $\mathcal B_D$ is nonempty. Indeed an unresolved edge needs a shared vector outside $\langle h\rangle$, so the two spaces must coincide. Propagate equality along paths. Conversely use $\langle h,b_D\rangle$ for any $b_D\in\mathcal B_D$. Distinct components need no agreement because the first check already handles all crossing edges. The resulting lift has at least $7^{n-2}|S|$ physical words.

This supplies an explicit design problem and a test for accidental reduction to a shared pair of checks. For each candidate compute or bound
$$
 L=\max_D |D|,\quad P=\sum_D |D|\,|\mathcal B_D|/7^n,\quad
 J=\#\{D\}.
$$
At least $\max(L,P)$ vertices work with a single shared pair, by taking a largest component or averaging the second check. At least $J$ work with the first check alone, by taking representatives. In fact if $G_h$ admits a coloring into $c$ parts, $|S|/c$ work with the first check. If **any** of these guarantees has root $t$, carry it straight into (1). To demonstrate an essential exponential advantage of component-dependent second checks all must fall exponentially short. Thus a genuine gain needs exponentially many components, exponential internal complexity, and exponentially rare compatible second checks on almost all the mass. These are conditional requirements for an advantage, not requirements for a solution by shared checks.

**Next construction test.** Choose $h$ and families of disjoint sets $D$ with no unresolved edges between sets. Within each set the shifts must all miss one hyperplane on the unresolved edges. Seek total size $t^{n-o(n)}$. Count the union before charging the two checks, even when many components need different choices. If an attempted scheme fails, distinguish a deficient union size, an unresolved crossing, and an empty $\mathcal B_D$. These are different defects. For general local spaces the first pinned functional is an extra restriction.

## A necessary negative control for the next design

There are native supports of linear required **shared** rank for the entire set and local rank one, yet the advantage disappears by deleting half. For each nonzero $z\in\{0,1,-1\}^m$ make a pair with a distinct separated binary tag of length $2m$ and tails $0$ and $(\pi(z_j,0,0))_{j=1}^m$. Use quotient letters $0$ and $(3,6)$ in the tag. They separate by [direct enumeration](../checks/council.py). There are enough tags since $4^m>3^m$. Each component is one edge of shift $(0,z)$, so one local check suffices and a first functional on the tag can be added. Any common linear map detecting all these shifts must distinguish all $2^m$ binary tail vectors since their differences are exactly the ternary vectors. Its rank is at least $m\log_7 2$. Yet one endpoint per tag gives an ordinary independent set. This refutes measuring the benefit of switching checks by the rank required on the entire set. The target is absolute growth after accounting for any extraction loss.

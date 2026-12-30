# Seven-letter paths that survive arbitrary assignment and deletion

[Allocation](../../2026-12-27_move99-configuration-entropy/ALLOCATION.md) tests absent or sparse partners. [Component balance](../../2026-12-27_move99-configuration-entropy/BALANCE_COMPONENTS.md) tests whole components. Both can miss bottlenecks inside a connected component with equal sides and large degrees. Here a single path must pass through **seven distinct words**, and the paths packed at one coordinate cannot reuse any word. [Unequal fibers](HEAVY_SLICES.md) shows why the growth rates of positive Fourier measurements alone do not certify extraction.

## A bound for arbitrary sets of words

Let F be any nonempty set of M words of length n. Assign each unordered pair either to a coordinate where its letters differ by two or three modulo seven, or to an exception graph U. This includes every confusable pair in U. Let H be one plus its average degree. At each coordinate independently choose any starting letter and step $+2$ or $-2$. Make seven layers of the words in this cyclic order. Join consecutive layers using only the pairs assigned to the coordinate. Do not wrap the last layer to the first. Let $P_i$ be the maximum number of vertex-disjoint paths from first to last. Reuse between different coordinates is allowed. Put
$$
 p=\frac{\sum_i P_i}{nM}.
$$
Then, for each certified pair $(t,l)$ in the following display,
$$
 \boxed{(M/H)^{1/n}\ \le\ t(1+l/t)^p,\qquad
 (t,l)=(3.204244,3),\ (3.31758161,0.001).} \tag{1}
$$
If all $P_i=0$, $(M/H)^{1/n}\le3.167185$.

Consequences, with **all assignments and orders** covered:

* A separated code of root at least 3.25885 has $p>51/2000=0.0255$ with U empty. Thus even the currently attained asymptotic rate forces more than 17.85 percent of word-coordinate incidences into paths. A near-theta family with $H=e^{o(n)}$ has $\liminf 7p>0.599$. The strict numerical comparisons have rational checks.
* In fact at theta rate **all but a vanishing fraction of the coordinates** separately admit at least $0.599 M/7$ such paths. One may discard any extra pairs of subexponential average degree into U before the test. For every retained subset of relative size $e^{-o(n)}$ the same statement holds with its own size and assignments since its average exception degree grows at most by the inverse retained fraction.
* A way to prove strictness is to find a fixed positive density of sites with fewer paths than this threshold simultaneously on every putative theta-rate code, by allocating its pairs. It suffices to do this after any rate-preserving restriction chosen by the proof. The separate minima for different sites need not be simultaneously realizable.

## Proof and reproducible certificate

Take minimum vertex cuts, including endpoints, of size $P_i$ by the integral max-flow theorem with unit capacities at split vertices. Mark deleted words D. Mark the rest R if reachable from a remaining first-layer vertex and U otherwise (here U is a status, distinct from the exception graph). Layer zero has no U and layer six no R. There is no assigned edge from R at layer j to U at layer $j+1$.

The 19 types are (layer,status). Mark an unordered pair of different types as free if their layers coincide, differ by 3 or 4 modulo seven (physically adjacent), or form the forbidden R-to-U pair. Every pair assigned here therefore has distinct types **outside** the free pairs. The [integer data](../checks/seven_paths.txt) supply Y supported only on the free pairs, with zero diagonal, such that
$$
 W=tI+l\,\mathrm{diag}(1_D)+Y-\mathbf1\mathbf1^\top\succ0.
$$
The 12-type version drops D and uses $t=3.167185,l=0$. Rows in the file give the strictly lower triangle only on the allowed support of Y, scaled by $10^{10}$, after each parameter header. [Integer verifier](../checks/seven_paths.py) checks every leading principal minor by fraction-free elimination. A floating point SDP minimizing t suggested the entries. Some solver runs warned about precision. No numerical feasibility claim is needed.

Choose vectors with Gram W and append a common unit coordinate orthogonal to their span. The resulting vectors have squared norms $t+l1_D$, unit overlap with the appended handle and zero inner product on every assigned pair. For each word tensor the normalized vectors. These are orthonormal on every independent set of the exception graph. A uniform random ordering retains an independent set by keeping each vertex earlier than all its neighbors. Thus Bessel gives the stronger bound
$$
 \sum_x\frac{1}{1+\deg_U(x)}\prod_i(t_i+l_i1_{x\in D_i})^{-1}\le1. \tag{2}
$$
The parameters may differ by site. An ordinary Lovász representation of squared price T can be used at any other site. Taking the geometric mean and using concavity of log for the degrees proves (1).

In particular if J is a set of sites each with $P_i\le0.599 M/7$, take the small penalty there and the ordinary representation elsewhere. Then
$$
 |J|\log\left(\frac{T}{3.31758161(1+0.001/3.31758161)^{599/7000}}\right)
 \le n\log T-\log M+\log H.
$$
The coefficient is strictly positive. The claim is asymptotic. This small coefficient should not be interpreted as a practical finite-length threshold.

## Choosing the boundaries first

At any set J of sites give each word one of the legal statuses above, with no reachability requirement. Declare an unordered pair exceptional if every separating coordinate belongs to J and crosses a consecutive R-to-U boundary in layer order. Assign other pairs at any remaining permitted separation. After deleting the D words at a site, no path can traverse all seven layers there, since it must go from R to U. Conversely the minimum cuts above produce such statuses, so optimizing over boundaries loses nothing (new exceptions are a subset of the old ones).

In particular fix **any** one step-two chord on each site of J. Choose a layer order containing it, mark R up to that edge and U thereafter, and use no D. For a code let H be one plus the average number of partners whose separations are all in J and exclusively on their prescribed chords. Then
$$
 H\ge (M/T^n)(T/3)^{|J|}.
$$
Indeed the chord and its middle letter form a triangle in the enlarged confusability graph, and the other four letters split into two edges. Use one orthogonal direction per clique in (2). This is a deterministic average bound, without the extra prediction and distance requirements in [Chord](CHORD.md). Thus a fixed common boundary per site already fails as a way to prove strictness when the budget is subexponential and J has positive density. The test allowing D and word-dependent boundaries asks how cheaply that obstruction can be dismantled.

## Why this detects geometry

Take seven equal layers, each partitioned into groups of proportions 0.9 and 0.1. At the first step join the large group only to the next small group and the small group to everyone. Use complete bipartite graphs between every other pair of separated labels. All assigned two-label graphs are connected, balanced and have linear minimum degree. Yet deleting the two small groups cuts all paths at cost $0.2M/7$. This is a local obstruction, not a full code.

The root-only construction of [Last block](LAST_BLOCK.md) can have exponential H on the whole set. After keeping one separated branch the theorem applies with no exception cost. For [unequal fibers](HEAVY_SLICES.md) every rate-preserving restriction retains exponential H, so no near-theta conclusion applies. On a keyed pentagon the seven types and the modular step calculation are unavailable. The direct proof of (2) uses only a valid local Gram, and the numbers above are specific to the heptagon. They give no new W32.3 or Haemers graph bound.

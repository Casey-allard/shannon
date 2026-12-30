# How much can adaptive trimming keep?

[Local flips](LOCAL_FLIPS.md) allows random boxes to retain almost all points if rare activations are ignored. [Ambient sampling](AMBIENT_SAMPLE.md) bounds extraction of whole words. Here each box can choose its own Boolean mask after seeing all boxes. The restriction concerns the description length per mask. [Checks](../checks/trimming.py) · [G197](../G197.md#adjudication).

## Common intersections

Take $M=\lfloor R^n\rfloor$ independent uniform translates of the binary cube in $\mathbb Z_q^n$, q equal to 5 or 7. Each owner i chooses a subset of its binary offsets from a preassigned library with log cardinality at most $\exp(o(n))$. Retained parts must be disjoint. For fixed $k\ge2$ put $b=2^k-1$. Suppose for every $1\le t<k$
$$
 D_t=q^t\frac{(2^{t+1}-2)4^{k-1-t}+(2^{k-t}-1)^2}{b^2}<R^t. \tag{1}
$$
With high probability **every** such assignment has mean retained fraction at most $1/k+o(1)$. In particular k=10 works at R=3.25 and k=13 at R=3.31 for q=7. The pentagon at its capacity permits k=3.

Fix the first owner and its box. An ordered tuple of k distinct indices starting there succeeds if the boxes intersect. Its probability is $p=(b/q^{k-1})^n$. In each coordinate the other origins relative to the first are all in $\{0,1\}$ or all in $\{0,-1\}$. Weight a success by the fraction of the common intersection retained by the first owner's fixed mask. The mean is $p\rho$ for mask density $\rho$, by reflecting individual coordinates about the midpoint of the first box.

Two tuples sharing t additional indices have joint success probability $p^2D_t^n$. In one coordinate there are $2^{t+1}-2$ nonconstant common patterns, each fixing a side for both tuples, and one constant pattern allowing either side independently. Disjoint tails are independent conditional on the first box.

Let X sum weighted successes for a root over a pool of N other indices and $E_N=(N)_{k-1}p$ denote the expected unweighted count using falling factorials. Bounding products of weights by one and counting pairs by overlap gives
$$
 \mathrm{Var}(X/E_N)\le C_k\sum_{t=1}^{k-1}N^{-t}D_t^n.
$$
This is exponentially small even with $N=\lfloor(M-1)/L\rfloor$ for $L=\lfloor e^{\delta n}\rfloor$ and sufficiently small fixed positive $\delta$ by strictness.

Uniformly partition the other indices into L such pools, ignoring the remainder. The average Y of their normalized sums has conditional expectation, given all boxes, equal to the full normalized sum Z by uniform sampling. For a fixed partition, conditional on the root, the pools are independent. Each normalized sum misses $\rho-1/n$ with probability exponentially small by Chebyshev. The chance at least $L/n$ miss is at most $\exp(-\Omega(L))$ by a binomial union bound. Thus $Y\ge\rho-2/n$ except with that probability. For $\rho\le3/n$ the desired lower bound is automatic. Otherwise if $Z<\rho-3/n$, Markov gives conditional probability at least $1/n$ of $Y<\rho-2/n$ by nonnegativity. Hence the lower bound for Z holds simultaneously for all roots and library entries by a union bound, even for adaptive choices.

For the full mask, average Z over roots tends to one in probability by the variance bound and triangle inequality in mean absolute deviation. For each unordered successful tuple the k retained fractions sum to at most one. Summing over orderings proves the assertion.

## From local changes to short descriptions

For a nonempty retained mask let u bound the number of missing neighbors at every retained vertex within its own cube. Let a bound how many other available steps can activate any one missing direction. Every deleted vertex has at most $1+u+a$ retained neighbors. Indeed take one retained neighbor x reached along j. Any other retained neighbor of the deleted vertex either corresponds to a missing step at x or to a step activating j there.

By the [asymmetric certificate bound](https://arxiv.org/abs/1306.4466), each deleted vertex belongs to an entirely deleted face of codimension at most
$$
 h=2^{u-1}(1+u+a).
$$
For completeness take a maximal deleted face through that vertex of codimension d. Each of its d parallel neighbors has a nonempty retained part of relative size at least $2^{1-u}$ by cube edge isoperimetry, since one direction is already lost. Their summed relative size is at most $1+u+a$ by averaging over the deleted face. This proves the bound. Full and empty masks are trivial.

If $h=o(n)$, there are at most $\sum_{j\le h}\binom nj2^j=\exp(o(n))$ eligible faces, so unions of them give the required library size bound (use any deterministic sublinear envelope). For bounded u and sublinear a the result applies. Each nonempty mask has density at least $2^{-u}$ again by edge isoperimetry. At k=13 and $u\le3$ at most $8/13+o(1)$ of the owners can remain nonempty. Dropping a constant fraction preserves the rate.

## When other original boxes must be avoided

For k=2 the same argument gives a stronger per-owner conclusion. For fixed bounded u and $a=o(n)$ every nonempty mask meets at least
$$
 (2^{-u}-o(1))(M-1)(3/q)^n
$$
other original boxes simultaneously whenever $R>q/3$. Each weighted success is at most one. Consequently even one surviving owner that avoids all original competitors requires a linear activation somewhere. This holds uniformly with $a\le c n$ ruled out for some small fixed c, since the face count then has exponent at most $H(2^u c)+2^u c\log 2<\delta$ for sufficiently small c, with H binary entropy in nats. Below $q/3$ the expected fraction of boxes meeting any other vanishes by a union bound, so almost all can survive whole. At the target rate a repair must coordinate which side relinquishes an overlap on exponentially many incidences per surviving owner, or leave these mask assumptions.

The argument uses cube geometry and independent sampling throughout. It makes no inference on W32.3 or the Haemers graph. Keyed pentagon codes are structured, outside the sampling premise.

## Rate obstruction even after arbitrary reassignment

This argument drops **all** mask and ownership assumptions. Let U be the union of the M original output boxes, $1<R<q/2$ fixed. Write A for the largest separated subset of their origins. With high probability the largest number of disjoint full boxes of arbitrary origins inside U lies between A and $A n^{O_R(1)}$. Even repartitioning the outputs from scratch preserves the exponent.

**Alignment.** Simultaneously for every covered binary face (any axes, any fixed complementary values), some sampled origin differs from the face origin on only a bounded number of its varying axes. Indeed for a fixed face let X count the fraction covered by one random box. Its mean is $(2/q)^n$ by averaging over the points. A nonzero fraction is $2^{-j}$ where j counts unequal starts on varying axes. Choose d with $2^d\log(q/(2R))>\log(2q)$. If all contributions have $j\ge d$ yet the face is covered, the sum over boxes of $Y=2^d\min(X,2^{-d})$ is at least $2^d$. The independent [0,1] variables have total mean at most $2^d(2R/q)^n$. Exponential Markov with parameter $n\log(q/(2R))$ and convexity of the exponential bounds the probability by
$$
 \exp(2^d)(2R/q)^{n2^d}.
$$
Union bound over $(2q)^n$ faces. This even tolerates any fixed fractional coverage by increasing d.

First fix one axis set and one common assignment to all complementary coordinates. For disjoint faces in this single slice, group their chosen sampled origins by the signed displacement on varying axes. There are at most $P=\sum_{j<d}\binom nj2^j$ groups. Each group projects to a common translate of separated words, so the original sampled words are separated too. Hence at most PA such faces occur. Taking all axes proves the full-box claim. The lower bound uses the original boxes at a largest separated subset.

Now any induced occupancy S inside U satisfying [local flips](LOCAL_FLIPS.md) with maximum cost K obeys
$$
 |S|/2^n\le PA\sum_{i\le K}\binom ni(q/2)^i.
$$
Every point lies on a maximal face omitting at most K axes. Sum over omitted sets and their fixed values, using disjointness for each choice. In fact the same count bounds the fraction of points lying on any such large faces even without a uniform cost bound, provided the induced neighbor condition holds.

For q=7 and $R\le T$ the [ambient containers](AMBIENT_SAMPLE.md) imply $A\le2.854^n$ with high probability. Indeed each container gets expected sample count at most $(6.02T/7)^n(1+o(1))$ and the binomial tail at $2.854^n$ beats the stated container count. Thus $K=o(n)$ cannot exceed root 2.854, and even $K\le n/50$ gives root at most
$$
 2.854\exp(H(1/50))(7/2)^{1/50}<3.23.
$$
This is below the established lower bound. A density approaching T requires exponentially few points on faces of codimension at most n/50 in this source. For a pentagon the alignment proof is unchanged but we do not import the heptagon constants.

**Consequence for construction.** A source with a small separated subset needs faces whose coverage is distributed over many distant origins. For a full packing of size B, at most PA boxes can even have a contributing origin at distance below d. This deterministic counting condition isolates the required violation of random alignment. It also exposes a circular shortcut if one simply chooses an already separated source.

## Biased sources and a sharp threshold for reaching theta by random coverage

Fix $1<R<7/2$. Even if the sampler chooses among $\exp(o(n))$ prescribed product distributions on origins, with arbitrary coordinate biases, the probability of repacking at the Lovász rate tends to zero. More precisely there exists $\eta(R)>0$ such that with high probability every separated family of arbitrary new boxes contained in U has size at most $(T-\eta)^n$. Each of at most $R^n$ draws may choose its mixture adaptively from earlier draws, provided its conditional law is a mixture of these profiles. The library is fixed before sampling. At root $7/2$, $n^2(7/2)^n$ uniform draws cover the entire space with high probability by the union bound. Thus this threshold for supplying a theta-rate packing is sharp **conditional on theta equality**, and the obstruction below it is unconditional.

For profile p define two functions of the letter x at site i,
$$
 p_i(x),\qquad g_i(x)=p_i(x)+[p_i(x-1)+p_i(x+1)]/2 .
$$
Their uniform means are $1/7,2/7$. The product of the second functions is the expected fraction of the box at word x covered by a draw from p. Fix small $\epsilon>0$ with $R(2/7+\epsilon)<1$ and $6.02R(1/7+2\epsilon)<3.1$.

Call a word typical if, for every profile, each of the two site averages at the word is at most its uniform mean plus $\epsilon$. In **every** code the number of atypical words is at most $T^n e^{-\Omega_\epsilon(n)}$. Indeed apply the [diagonal perturbation](../../2026-12-27_move99-configuration-entropy/JOINTTYPE.md#step-1-uniform-marginals-with-exponential-errors) with a different centered prescription at each site. Constants can be uniform by linearity of B on a fixed basis and boundedness of the entries. The product dominates $J/T^n$ in PSD order, and on the exceptional subcode its diagonal entries are bounded by $\exp(n(z\epsilon+Cz^2))$ for small fixed negative z, with off-diagonal zero. Test with the all-ones vector and sum over the subexponential library. The exceptional count is deterministic and holds also for codes chosen after sampling.

For every typical word, arithmetic-geometric mean bounds each conditional expected covered fraction by $(2/7+\epsilon)^n$. Here we apply alignment only to full n-boxes, so every coordinate varies. No fixed-coordinate estimate is needed or asserted. The exponential moment argument applies with this bound, since it iterates by conditional expectation. With high probability all covered typical boxes simultaneously have a contributing origin within constant distance. Each such origin has first average at most $1/7+2\epsilon$ for every profile for large n. Call this latter set V. Each word in V has conditional draw probability at most $(1/7+2\epsilon)^n$, again by arithmetic-geometric mean.

Each ambient container intersected with V therefore receives expected count at most $(3.1)^n$ for large n, with the same deterministic upper bound on the sum of conditional probabilities. Iterating the Bernoulli exponential moment at parameter one bounds the chance of count above $3.2^n$ by $\exp((e-1)3.1^n-3.2^n)$. This survives the union over containers. Grouping by displacement as before, the typical packing has at most $P\,3.2^n$ boxes. Adding atypical words gives the claimed strict loss. No estimate on unrestricted capacity follows. A candidate escaping this argument needs more than retuning independent letter probabilities within this library.

**Exponential resource consequence.** The proof has slack. For fixed R choose $\gamma>0$ smaller than half the exceptional decay exponent per test and small enough that multiplying both strict inequalities for $\epsilon$ on the left by $e^\gamma$ preserves them. The library may have $e^{\gamma n}$ entries. Even a conditional law dominated pointwise by $e^{\gamma n}$ times some such mixture is allowed, since this only multiplies the two conditional bounds by that factor. Hence at $R=T$ any successful source needs an exponential number of product profiles or an exponential likelihood excess over them. This conclusion concerns the specified sampler, not the complexity of a decoder.

## Which full boxes are new?

Gemini G197 obtained an upper count by an exponential moment split. Here is a refinement using the fractional form of alignment. In the uniform model, with high probability **every** full box gets less than 1/8 of its volume from origins at distance at least d, for sufficiently large fixed d (use the truncated sum above with threshold $2^d/8$). At each start absent from the sample, the nearby contributions cover at most half apiece. Two of them can cover more than 7/8 only when they are the two opposite halves along one axis. Indeed a smaller contribution is at most 1/4, and perpendicular halves cover 3/4.

The expected number of starts with three or more nearby contributing draws is at most $q^n(MP/q^n)^3$. This is exponentially smaller than $(R^2/q)^n$. The number of starts with opposing neighbors is at most the number of unordered pairs of draws differing by two in one coordinate only. Its mean is $\binom M2 2n/q^n$ and the indicators are pairwise independent by conditioning on a shared draw. Thus at $\sqrt q<R<q/2$ the number of new full boxes is
$$
 (1+o(1))n M^2/q^n
$$
with high probability. For the lower bound, a counted pair determines its unique midpoint and covers its box. Pairs with a third draw nearby (including the midpoint itself) have expected count at most $\binom M2 (2n/q^n)MP/q^n$, negligible. All remaining midpoints are distinct and new. Below $\sqrt q$ there are no new boxes with high probability. This counts availability, without requiring disjointness. The gain from any repacking over A is at most this count, even when selecting the packing after seeing the sample.

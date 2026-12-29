# Local changes of genuine missed differences

[Wiring](POOLS.md) · [Sampling](ROOT_LAW.md) · [Constants and switches](../checks/flexible.py) · [Integer recursion](../checks/flexible.cpp) · [Linear repair](LINEAR_REPAIR.md)

B155 changes the product and B159 changes rows. Here keep the whole physical product and the sparse basis. Expose a finite tree of rows and ask which changes are possible with boundary fixed. The conclusions concern a selected B131 sequence.

Take physical triples $x_b=(u,v,w)\in J^3$, $J=\{0,\pm1\}$, board map $A x_b=(v+w,u+v-w)$ and [ports](FEED.md) $22,25,31,36,13$. A missed difference is nonzero with every signed output in $J$. Its weight is
$$a(x)=L^{\otimes3m}(x)L^{\otimes k}(HA^m x),\qquad L(0)=1,\quad L(\pm1)=u_*=1/(2\cos(\pi/7)),$$
with $L$ zero elsewhere. Write $B=1+2u_*$ and $T=7/B$. By B131 the off-zero mass lies between $T^{3(\rho-5/3)}-1>0$ and $e^{o(m)}$, and every missed difference uses at least $\delta_*m$ nonzero boards for fixed $\delta_*>0$.

## Tree messages

Distance between boards counts traversed rows. Direct a board toward an incident parent row. At depth zero keep its triple fixed. At depth $D>0$ expose all four other rows and their children, continuing to depth $D-1$. The message is the set of parent-port values possible by changing only the nonleaf triples, satisfying every exposed row. It contains the actual value. The parent row itself imposes no constraint yet. A board is bad if any of its five messages is not the whole field.

On a fixed tree start triples independently with probabilities $L^{\otimes3}/B^3$, multiplying by $TL$ of each exposed signed row sum. This is normalized even conditional on the root triple. Each child port has vanishing Fourier coefficients at $\pm1,\pm2$ under the starting law (the checker finds an input coefficient landing on $\pm3$ at each frequency). Integrating a bottom row gives one since $\widehat L$ vanishes at $\pm3$. Iterate. Each row couples the independent child subtrees with density at most $T$ given the parent triple. Distinct outgoing rows are conditionally independent. Negating a child subtree negates its message and preserves its internal law, so all signs can be taken positive by row and subtree reflections.

Uniform failure bounds for one directed message at odd depths are
$$e_5=0.00002,\qquad e_{D+2}=(24T^3+4T)e_D^2.$$
Indeed any full child releases its row. A triple restricts its parent only if both children failed, probability at most $Te_D^2$. With only one pair row restricting a board, that port is among 3,4,5 and allows a translate of $J$. Every other port then takes at least five values by enumeration. Thus the probability of sending fewer than five at depth $D+1$ is at most $6T^2e_D^2$: for $t$ triples use $t+\binom{4-t}2\le6$ and conditional independence for pairs. Five values release even a pair since their sum with $J$ is full. At depth $D+2$ sum the bounds over at most four pairs and four triples. For triples use monotonicity under extension, since the truncated tree has the same marginal law and the old choices remain available. Failure decays doubly exponentially.

### Integer certificate

The Python checker brackets $u_*$ using $z^3-2z^2-z+1$ on its decreasing branch near .555 and verifies the six lower constants for the triple and row laws. The C++ checker multiplies scaled integers with downward rounding in 128 bits at scale $10^{14}$. Messages retain actual symbol and seven-bit attainable set. Row convolution adds child sets, takes $J$ minus their sumset and weights by $TL$ of the actual sum. At each board intersect four constraints on the 27 triples and project to the parent port.

Types in order are R, U, long V, short V and W. Unknown child types occur on global ports and the long/short V child of internal rows. The operation `meet` takes minimum mass on each nonsingleton set for each actual symbol across types, assigning remaining lower marginal to the singleton. This is domination by inclusion. Couple common mass to supersets and shrink unused sets to the true symbol, whose marginal is fixed by normalization. The recursion preserves this coupling since sets increase under the operations and the tilt depends only on actual symbols. Rounding discards mass. Minimum certified full mass over the 25 directed types at depth five is $99998267960963/10^{14}$.

## Transfer to a selected sequence

For each sufficiently large fixed odd $D$, write $b_D=20e_D/\delta_*$. On a common B131 sequence,
$$\sum_{x\ne0:\,\#\mathrm{bad}_D(x)>b_Dm}a(x)\le e^{-c_Dm}$$
for some $c_D>0$. Failure depends only on board values.

Extend [B147](ROOT_LAW.md#integral-for-the-unexposed-matching) as follows. Sample independent pairs of uniform roots. Expose a full depth-$D$ tree at the first with five top rows, and just the board at the second. Use the test
$$h=1+1_{\text{first bad}}1_{\text{second nonzero}}.$$
Require disjoint tree exposures for $\lfloor\alpha m\rfloor$ pairs. Given exposed matches, residual permutations in every pool are uniform. B147's integral uses the same variables per original pool and polynomial correction factors bounded by the old ones, together $e^{o(m)}$. Untouched board estimates stay unchanged. Sum touched triples with physical weights, unexposed port factors as in B147 and the exposed signed rows.

At the $P$ endpoint four unexposed tests force each leaf to zero since nonzero boards have at least two hard ports. Work inward to force zero throughout, giving test value one. At the $\delta_0$ endpoint removed shares sum to one per exposed row up to $o(1)$, yielding exactly the tree law in the limit. The pair expectation is at most $1+5e_D$ uniformly over shapes. Continuity is uniform at fixed depth.

Fix integral variables before averaging exposures. If at least $\eta m$ boards are outside the two endpoint neighborhoods, untouched board slack absorbs bounded contractions for small $\alpha$. Otherwise these bad inputs form a fixed set and all other boards share one endpoint by the global ports. In **every completion** of earlier exposures, at most $O_D(\eta m)$ roots are close enough to touch the fixed set by bounded degree. Average over completions and fresh uniform roots, with disjointness failures counting zero. No individual pool size enters. Choosing neighborhoods and $\eta$ sufficiently small gives the B147 upper estimate $e^{o(m)}(1+6e_D)^{\lfloor\alpha m\rfloor}$.

On the claimed exceptional event the independent pair mean exceeds $1+20e_D$ by distance. Growing girth and bounded degree lose only $O_D(\alpha+1/m)$ per pair on requiring disjointness. Taking $\alpha$ small gives exponential decay in expectation intersected with the girth and distance events. Markov and [B131 diagonal selection](POOLS.md#girth-and-the-actual-number-of-collisions) give the assertion simultaneously for each fixed depth, with depth-dependent exponents.

## Extensive physical characters

Let $f(\xi)=\sum_{x\ne0}a(x)\omega^{\xi\cdot x}$ with $\omega=e^{2\pi i/7}$. For every fixed $\epsilon>0$,
$$\max_{\#\{b:\xi_b\ne0\}\ge\epsilon m}|f(\xi)|\le e^{-\Omega_\epsilon(m)}.$$
Fix a maximal packing of active centers separated by more than $2D+4$ steps. Its size is at least $\epsilon m/11^{2D+5}$. Choose $D$ so large that $11 b_D$ is below half this density.

Condition on the exterior of the radius $D+1$ balls including their leaves. Feasibility and weights factor over interiors. The exterior cannot be zero on a missed difference since each occupied interior alone would violate distance. At a center with full child messages the center can take either endpoint of any of the [three independent switches](../checks/flexible.py) with **identical** surroundings. The two port values differ in $J-J$ on each row, so use a child to realize a common offset placing both in $J$. Choose a switch detected by the center character. Both assignments have probability bounded below at fixed depth by finite size and positive allowed weights. Their phases differ, so the conditional character modulus is bounded strictly below one. Every exterior admitting a good word has linearly many such balls. Other exteriors cost exponentially little by the transfer estimate. Multiply the bounds and use total mass $e^{o(m)}$. This is uniform even for characters chosen after the signing. It leaves frequencies on $o(m)$ boards untreated.

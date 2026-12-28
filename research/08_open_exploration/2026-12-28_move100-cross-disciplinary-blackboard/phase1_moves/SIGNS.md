# The limit of aggregate sign information

The old [sign estimate](PINNING.md) permits a small mean endpoint mass. One might hope that keeping that mass, or knowing the composition in each of several groups, would force the missing 1%. We can determine exactly what those scalar hypotheses imply for separated words in a product of triples. This control does not realize the full observation process in [HISTORY](HISTORY.md).

## Sharp scalar problem

Let a posterior on separated ternary words have entropy per site tending to $r$, mean endpoint mass tending to $t$ and two independent draws. The smallest possible limiting mean fraction of opposite signs is
$$
 \min_\nu \int 2s^2p(1-p)\,d\nu,\qquad
 \int s\,d\nu=t,\quad \int s h(p)\,d\nu\ge r,
$$
where $\nu$ is a probability on $[0,1]^2$ and $h$ is binary entropy. The same infimum holds with uniform distributions, fixed compositions up to rounding, vanishing mean pairwise site information, and exponential concentration of the distance at any fixed tolerance.

For necessity use the empirical distribution of the endpoint masses $s$ and conditional minus probabilities $p$. Opposite signs have probability $2s^2p(1-p)$, and disjoint sign cylinders bound entropy as in ENDPOINTS. Take a weak limit. Conversely a minimizing distribution exists by compactness on the feasible range $0\le r\le t\log2$. The three integrals can be realized by at most four atoms by convexity in three dimensions. If necessary move $p$ toward its nearer deterministic sign continuously to obtain equality in entropy without increasing cost. Use a product of separate codes with lengths approaching these proportions.

## One atom

For length $m$ take depth $k=\lfloor sm\rfloor$. At each node of a binary tree choose independently conditional on the ancestors a uniform coordinate unused on that path. The two children prescribe opposite endpoints there. A leaf uses centers elsewhere. Keep only paths with exactly $\lfloor pk\rfloor$ minus choices, with uniform weight. Every distinct pair separates at the first branch where it diverges. The entropy per site tends to $s h(p)$. Deterministic or zero-depth cases are immediate.

For two random paths with $0<p,s<1$, the probability of a common prefix of any sufficiently small fixed positive fraction of $m$ is exponentially small. This follows by sampling signs without replacement since each sign retains a positive fraction during that prefix. After a split, the two remaining coordinate assignments are independent uniform injections on the remaining coordinates under the tree randomness. Their opposite-sign count is the sum of two hypergeometric intersection counts. When the discarded prefix length is at most $\epsilon m$, including the split, the conditional mean differs from $2s^2p(1-p)m$ by $O(\epsilon m+1)$. Choose $\epsilon$ small for a given tolerance and use sampling concentration. The same proof applies at $s=1$. Markov and diagonal selection give deterministic trees with exponential tails at every fixed tolerance.

For these deterministic trees impose the greedy pins of HISTORY without an initial observation. They have at most $\lceil\sqrt m\rceil$ sites, with mean conditional pairwise site information $O(m^{-1/2})$. Choose a cell with information $O(m^{-1/4})$ or less and mass at least $\exp(-m^{2/3})$. Such cells have total mass tending to one by Markov and counting. Its uniform distribution preserves the composition and limiting entropy. Redrawing in that cell multiplies any original two-word tail by at most $\exp(2m^{2/3})$, so the limiting distance is unchanged. A finite product preserves all claims.

## Concrete obstruction

For $r=.04436$ and $.30\le t\le.55$, take $z=1-t$, $a=r/\log2$. On a fraction $z+a$ use one atom with $s=a/(z+a), p=1/2$. On the rest use deterministic endpoints. The fraction of twos tends to
$$
 \frac{a^2}{2(z+a)}<.0041 .
$$
One can allocate the deterministic endpoints to achieve either sign frequency at least $a/2$ provided the two add to $t$. At $t=a$ this also attains the earlier sign-only bound. Thus higher mean endpoint mass does improve the original estimate but cannot by itself give 1% at the last entropy floor. This argument does not impose a pointwise value of $s$ or a joint law across different frames of the same code.

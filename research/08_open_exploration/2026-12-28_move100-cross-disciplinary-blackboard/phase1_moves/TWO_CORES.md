# B151 · Two positive lifts with the same deficient spectrum

[Local correction and global norm](EXTENSION.md) · [Empirical target](ROOT_LAW.md) · [Cutoff test](POOL_TAIL.md)

B149 refuted a restoration with the correction depending only on the first output. B150 changes the correction away from the allowed outputs. We now obtain **both** separate positive lifts, with exactly the same final physical weight and a limiting spectral value of $.6$. This does not supply a common positive lift before both pools or the other three ports of B131.

## Construction

Use two global pools on a connected simple cubic bipartite graph with $r$ triples on each side, $m=3r$ boards, and girth tending to infinity. These can be selected along with B131. Indeed in the random matching the chance of a component with at most $r/2$ vertices per side is bounded by
$\sum_{j=1}^{\lfloor r/2\rfloor}\binom rj^2/\binom{3r}{3j}=o(1)$
by $\binom{3r}{3j}\ge\binom rj^3$. This is compatible with each fixed girth selection.

Write $v_i=H_i d$, $M_i=T^r L^{\otimes r}(v_i)$ and $c(d)=\cos(2\pi\sum_j(v_1)_j\,3/7)$. Use the board cutoff $E=1_{\mathrm{wt}(d)>.01r}$. For $i=1,2$ let $D_i$ denote the B150 factor on triples of pool $i$, with the other port used in the correction. Reflection in the second board coordinate exchanges the ports and preserves $\kappa$. Absorb the chosen pool's signs by board negations. Set
$$
 F_i=\delta_0+ E M_{3-i}\left[6T^r\kappa^{\otimes m}-.8 c(d) D_i^{\otimes r}\right].
$$
The cosine always uses the **first** pool. The B150 estimate holds at arbitrary translates, so no symmetry of the modulation is required.

Each core has unit origin and lies between zero and $K^{\otimes m}$. Indeed the correction is bounded by $6.8T^{2r}\kappa^{\otimes m}$ and $T^2(T/7)^9<.04$. Erasing the correction costs exponentially little in absolute mass. Board support at most $.01r$ implies at most $.01r$ active outputs in either pool. The [B149 fiber estimate](RESTORE.md#normalization) thus applies. Before erasure the positive term has nonnegative transform. The two translated signed terms cost at most $.8(1+.27^r)$ by B150. Thus both cores have strictly positive transform for large $r$.

On restoring the missing pool the two weights agree pointwise,
$$
 F_i L^{\otimes r}(v_i)=\delta_0+ E (6-.8 c(d))\,P_*(d),\qquad P_*=M_1 M_2\kappa^{\otimes m}.
$$
The reason is $D_i=G$ on the allowed outputs. Each core has total mass $A_i=6T^r+O(1)$ since under independent $\kappa$ boards the other pool has independent triples with mean $1/T$ for each $L$ and the signed term is uniformly bounded in frequency. The projection of $F_i-\delta_0$ to $v_i$ has maximum at most $6.8(.86)^r$ by B149. Hence the projected convolution $F_i*F_i/A_i$ has maximum $O(.86^r+T^{-r})$ by Cauchy-Schwarz. The radius $.01r$ ball costs at most $(r+1)(600e)^{.01r}$, leaving exponential decay even with the $.005m$ cutoff cost of B141. This gives the low-support estimates of B141 for both pools.

## Spectral value

The total mass of $P_*$ is $1+o(1)$ by B149 connectivity. For $y=1,3$, its transform at $H_1^\top(y,\ldots,y)$ is at most $.82^r$ in modulus. Expand the second labels and apply the cubic Hölder argument of B150 with local factor
$$
 \sum_j W(j-y)\prod_{i=1}^3 V(j,k_i).
$$
The [checker](../checks/extension.py) bounds both weighted cubic norms. Thus the restored spectrum at zero tends to seven. At $H_1^\top(3,\ldots,3)$ it tends to $1-.4=.6$, since twice three is minus one. Any nonnegative subtraction from this spectrum preserves the deficit.

## The actual joint local test also passes

We prove the B147 conclusion for the replacement weight. It suffices to prove exponential concentration for $P_*$ since the off-diagonal contribution is bounded by $6.8P_*$. Choose independent fair signs. At board roots record the B147 stars, including signs.

Take $k$ independently sampled uniform roots and require pairwise distance at least a fixed large $R$ between their central edges (minimum endpoint distance). For a test $1\le f\le H$ on a star and such a fixed selection, integrate the marked stars in physical space and expand all unmarked triples in Fourier labels. Removing the two marked vertices per star leaves an induced graph of minimum degree at least two for large girth and $R\ge5$. Every component contains a cycle and hence at least the girth $g$ in vertices. On each remaining edge the factor $V$ forces both labels zero or both of magnitude two. A component of size $n$ therefore has an all-active contribution bounded in absolute sum by $(2W(2))^n$ before the marked stars are evaluated.

An untouched star with all outside labels zero contributes exactly $\pi(f)$ after averaging its signs. Any affected star costs at most $H$ by taking absolute values of the boundary characters and using normalization of the two restored rows. A component touching $b$ distinct stars has $n\ge b\lfloor(R-2)/2\rfloor$ for $g>2R$: choose one adjacent vertex per touched star, then follow disjoint initial paths inside the component using minimum degree two, separation and girth. Thus by choosing $R$ large depending on $H$, the factor $H^b$ is absorbed with a remaining cost at most $\theta^n$ for some $\theta<1$. Summing subsets of components gives at most $\pi(f)^k \exp(2r\theta^g)$, uniformly in the root locations. This uses the independence of the marked signs and the uniform absolute bound on unmarked edges for every signing.

For $k=\lfloor\alpha m\rfloor$ each new random root excludes at most $O_R(\alpha)$ of the board positions to maintain separation. If the empirical mean exceeds $\pi(f)+\epsilon$, the expected product on successful samples is at least $(\pi(f)+\epsilon/2)^k$ for sufficiently small fixed $\alpha$. Comparing with the preceding upper bound gives exponential decay in expectation over signs. Apply this to shifted indicators and their complements and select by Markov as in B147. The high-probability sign selection is compatible with the B131 events. Thus the genuine two-pool local dependence, including the conditional change in output activity, coexists with this deficit in the replacement model.

## What remains

The actual network has one nonnegative positive-definite residual factor $F_0$ with $F_i=F_0 L^{\otimes r}(v_{3-i})$. Our formulas determine such a function on the union of the two allowed strips by division, consistently on their intersection. They give no positive-definite completion on the complement. The live issue is whether a **single** residual factor can support the deficit. Even a positive completion would still need the other port tests to represent a real B131 wiring.

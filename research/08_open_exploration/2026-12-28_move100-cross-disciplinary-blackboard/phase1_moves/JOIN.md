# B152 · The direct product fails on adjacent triples

[Two separate lifts](TWO_CORES.md) · [Exact correction](EXTENSION.md) · [Checker](../checks/extension.py)

Let $R_i$ be the product over pool $i$ of the ratios $D_i/G$ from B151, defined as one outside board support. On the strip $v_i\in J^r$ we have $R_i=1$. The most direct common lift is thus
$$
 F_0=\delta_0+ E T^{2r}\kappa^{\otimes m}
       [6-.8 c(d) R_1 R_2].
$$
It has the required restrictions, nonnegativity and board envelope. The new assumption is independent multiplication of the two corrections outside the strips. This violates Fourier positivity on a B131 selection with expanding global graph.

## A local excess

Put $p_{ab}=\kappa(h_1=a,h_2=b)$ and let $m_{ab}$ be the signed marginal of $D$ on that board. The correction is symmetric in the three boards by uniqueness in its defining linear equations, and invariant under simultaneous negation. On an adjacent left-right pair of triples, average $T^2$ times their correction ratios over the five independent boards. All signs on the central board give the same answer since the leaf-integrated messages are even under board negation. Reflection exchanges the ports. Thus the expectation is
$$
 B=\sum_{p_{ab}>0}\frac{m_{ab}m_{ba}}{p_{ab}}>1.0009.
$$
The checker computes the fixed-point sum between $1.00094$ and $1.00095$. In the B150 error bound each unrounded marginal divided by its true board probability differs from the computed message by less than $10^{-6}$. Indeed before fixed-point rounding the error from the correction is at most $2\cdot10^{-8}T$ conditionally, and each nonzero denominator exceeds $.01$ with rounding errors below $7^4\cdot100/N$ per marginal. Messages are bounded by $T$ in modulus, so the error in the displayed sum is below $10^{-5}$.

## Choice of marked edges

The random cubic bipartite matching has with high probability some fixed edge expansion $\eta>0$ for sets of size at most $r$. Here are details to ensure compatibility with the girth selection. For a set of $n$ vertices, boundary at most $\eta n$ requires at least $k=\lceil(3-\eta)n/2\rceil$ internal edges. For $n\le\epsilon r$ and $\eta<.2$, a union bound over the vertices and the left sockets of these matches costs at most
$$\binom{2r}n 2^{3n}(n/r)^k\le[C(n/r)^{.4}]^n.$$
This sums to $o(1)$ for sufficiently small fixed $\epsilon$. For larger sets with $x r,y r$ vertices on the two sides and $3rz$ internal edges, the exact expected count is
$$
 \binom r{xr}\binom r{yr}
 \frac{\binom{3yr}{3rz}\binom{3r(1-y)}{3r(x-z)}}{\binom{3r}{3rx}} .
$$
At zero boundary $x=y=z\in[\epsilon/2,1/2]$ its log divided by $r$ tends uniformly to minus binary entropy at $x$. By continuity of the entropy exponent on feasible types the same strict negative margin, reduced if necessary, holds for small enough $\eta$ since $3(x+y-2z)\le\eta(x+y)$. Polynomial type counts suffice.

Choose $k=\lfloor\alpha r\rfloor$ pairwise distant central edges as in the B151 star proof, with fixed separation $R$ large and $\alpha>0$ small. Greedy packing suffices. Deleting the marked endpoints leaves a connected graph. Otherwise a component of size $n\le r$ meeting $b$ marked stars has boundary at most $4b$, while $n\ge b\lfloor(R-2)/2\rfloor$ by B151. Choose $R$ so this contradicts expansion.

## A negative averaged coefficient

Evaluate at $H_1^\top(s+x)+H_2^\top y$ with $s=(3,\ldots,3)$. Put $x=y=0$ at every marked pair, keeping the fixed $s$ on its left vertex. Elsewhere sample $x,y$ independently with law $W/T$. Averaging inserts $L$ at every unmarked vertex, making its correction ratio one. The board cutoff costs exponentially little uniformly, by the B149 ball estimate after averaging for unmarked vertices or directly before averaging by
$$
 6.8 T^{2r}(\kappa(0))^{3r}(r+1)(14400e)^{.01r},
$$
since $\kappa(0)=(T/7)^3$ is maximal and at most $.01r$ of $3r$ boards are active.

The negative translate with no remaining phase gives $B^k$ from zero labels on the unmarked graph. Other terms there have magnitude-two labels throughout by connectivity, so their total modulus is at most $T^{2k}(2W(2))^{2r-2k}$. This decays exponentially for sufficiently small $\alpha$.

The positive product and the other negative translate retain shifts of three and minus one respectively on all unmarked left vertices. Bound each marked star absolutely by $T^2$ after expanding the unmarked rows, including any incident boundary characters. At most $2k$ unmarked left rows neighbor marked right vertices. For these sum their own Fourier weights at cost at most $T$ per row, bounding their other board transforms by one. For the remaining at least $r-3k$ left rows use the B151 cubic norm below $.82$. Right variables with fewer than three factors receive missing factors one in Hölder, costing at most another $T^{3k}$ in total since at most $2k+3(2k)$ incidences are missing and each costs $T^{1/3}$. Thus $T^{7k}(.82)^{r-3k}$ suffices and decays for small $\alpha$.

The resulting average is $1-.4B^k+o(1)$, eventually negative. This refutes the displayed common lift. It does not exclude a joint correction supported where both strips fail. Such a correction can change the marked pair average, which no separate lift specifies.

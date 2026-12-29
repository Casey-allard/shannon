# B154 · Restoring separated rows amplifies a signed coefficient

[Shared letters](SHARED_LETTERS.md) · [Expansion and errors](JOIN.md) · [Exact intervals](../checks/port_gain.py) · [Full wiring](CAVITY.md)

B153 left the other ports free. Multiply its off-origin summand by $TL$ per extra physical row, keeping the unit atom unchanged. Allow a separate fixed choice of B153 ratio at each vertex subject to its symmetry, reflection, range, allowed fibers and six conditional equations per positive forbidden fiber.

On the expanding B131 selection of B152 take $k=\lfloor\alpha r\rfloor$ rows of ports 3–5 mutually far apart in the incidence graph for sufficiently small fixed $\alpha>0$. Greedy packing works even within a row class of positive density. Mark both global endpoints of every board in these rows. The $p\le3k$ central edges have the separation required in B152, within a row by growing incidence girth and between rows by construction.

Use the B152 frequency $H_1^\top(s+x)+H_2^\top y$, now taking each marked coordinate of $x,y$ independently uniform on $\{\pm2\}$. Elsewhere keep $W/T$. Unmarked vertices insert $L$ and their ratios disappear. For the negative translate with the shift canceled, first take zero Fourier labels on all unmarked vertices. At each marked endpoint use local signed coordinates and write
$$Q_c(i)=T\,\mathbb E[f(I,v)\cos(4\pi v/7)\omega^{c(2i+4j)}\mid I_1=i].$$
Here $j$ is the corresponding private letter. B153 balancing gives $Q_0(i)=1$ by averaging the diagonal frequencies $\pm2$. Reflection gives $Q_c(-i)=\overline{Q_c(i)}$.

Expand $TL(z)=\sum_\ell W(\ell)\omega^{\ell z}$. The relations
$$h_3=h_1-3h_2,\qquad h_4=-3h_1+h_2,\qquad h_5=h_1+3h_2$$
give on each central board the real average $\mathbb E_i Q_a(i)Q'_b(\pm i)$ up to conjugations. The unordered absolute frequencies are $1,3$ for $|\ell|=1$ and $1,2$ for $|\ell|=2$. For $\ell=0$ the average is one.

The checker uses one variable $p^{\otimes3}(I)Y_a(I)$ per sorted triple with $p$ here the B153 letter law. The six equations have rank six by an invertible minor. At each vertex four coordinates can be fixed at box endpoints with the other six determined. It enumerates all such charts with outward intervals, retaining boundary ties. Messages are affine and the endpoints can be minimized separately by bilinearity. The real dot product uses weights $p(0),2p(1),2p(1)$ with either imaginary sign. Certified lower bounds are $.001266$ for $1,3$ and $.006902$ for $1,2$.

Every new row thus gives a factor at least $g_* =1+(T-1)10^{-9}>1$ since it has at most three boards and nonconstant weights sum to $T-1$. The zero-label term factors across disjoint groups.

Apply B152 to the $p$ edges. Bound every new factor by $T$ and every marked cosine and ratio by one. The remaining unshifted labels, each shifted term before its scalar multiplier, and the cutoff respectively cost at most
$$T^{2p+k}(.72)^{2r-2p},\quad T^{7p+k}(.82)^{r-3p},\quad
6.8T^{2r+k}\kappa(0)^{3r}(r+1)(14400e)^{.01r}.$$
All decay exponentially for small enough $\alpha$. The average is at most $1-.4g_*^k+o(1)$ and eventually negative. Unscaled multiplication of a positive core by $L$ preserves positivity but loses the required mass.

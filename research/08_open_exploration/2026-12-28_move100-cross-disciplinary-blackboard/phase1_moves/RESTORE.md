# B149 · Restoring the second pool destroys the matched plateau

[Matched construction](MATCHED.md) · [Joint law](ROOT_LAW.md) · [Checks](../checks/root_law.py)

B148 left the second pool out of the core. Restore it as a product, without assuming that averaging over its labels preserves a bounded signed transform after normalization.

Use any B131 pair of global pools whose incidence graph on triples is simple, as holds at sufficiently large girth. Its $r$ left and $r$ right vertices are triples and its edges are boards. Absorb signs on the first pool into the boards. Right incidence signs remain arbitrary. Write $v=H_1d$, $s=(3,\ldots,3)$ and $M=T^r L^{\otimes r}(H_2d)$. Consider
$$
 F=\delta_0+1_{\mathrm{wt}(v)>.01r}\,M
 \left[6G^{\otimes r}-.8\cos(2\pi s\cdot v/7)D^{\otimes r}\right].
$$
Here $G,D$ are exactly B148. This is a **renormalized** restoration on the correction only. Simply multiplying the whole original kernel by the second pool preserves positivity, but loses the intended scale. At the displayed scale $F$ has a negative Fourier coefficient for all sufficiently large $r$. This rules out the same ansatz with any fixed positive coefficients replacing $6,.8$.

## Normalization

Write $h_1=22,h_2=25$ and $V(j,k)=U(jh_1+kh_2)=W(2j-2k)W(4j)W(4k)$. Expansion of $M$ supplies a right label $k$ with weight $W(k)$, with its sign adjusted on each edge. Values $\pm1$ give zero identically, so the remaining alphabet is $0,\pm2$. Restoring also the first $L$ product on $M G^{\otimes r}$ gives total mass
$$\sum_{j,k}\prod_i W(j_i)\prod_b W(k_b)\prod_{ib} V(j_i,\pm k_b).$$
The $T$ factors cancel. A nonzero term has labels either all zero or all of magnitude two on each connected component, since $V(0,\pm2)=V(\pm2,0)=0$. The all-active contribution on a component of $n$ vertices is bounded by $(2W(2))^n$. Hence this positive mass lies between one and $e^{o(r)}$ at growing girth. The signed and positive factors coincide after the first $L$ is applied.

The cutoff is harmless. For any specified $v$, the mass of $M G^{\otimes r}$ above it is at most
$$
 (1+2W(2))^r\left(\max_{k_1,k_2,k_3}\frac T7\sum_j\prod_i V(j,k_i)\right)^r<.86^r
$$
by inversion in each left sum and the triangle inequality. The checker bounds the maximum by $.50$. The ball has size at most $(r+1)(600e)^{.01r}$, so even the absolute erased mass is exponentially small by $|D|\le G$.

## A translated test

Take independent uniform $x_i=\pm2$ and evaluate at $H_1^\top(s+x)$. For the positive product, each left label is $1$ or $-2$. The first gives zero, and the second requires every adjacent right label active. The absolute contribution is at most $(.90\cdot2W(2))^r$ since $T\prod_i V(-2,k_i)<.90$.

The cosine produces two translated signed products with left labels $x$ and $x+2s$. For fixed right labels the local Fourier factor at left label $y$ is
$$
 T\sum_j q_{j-y}\prod_{i=1}^3 V(j,k_i).
$$
Averaging either translate makes every coefficient positive because $(q_{j-2}+q_{j+2})/2>.02$ for all $j$. Thus the second translated product cannot offset the negative contribution of the first. For the first, the averaged factor at an untouched left vertex equals one by $p(\pm2)=1$. With exactly one active neighbor it exceeds $.0005$ by keeping $j=3$ or $-3$ of matching sign, since $V(3,2)>.10$ and $V(3,0)>.28$.

Greedily select at least $r/7$ right vertices with disjoint left neighborhoods. Sum only labelings supported on that set. The averaged first translated product is at least
$$
 (1+2W(2)\cdot .0005^3)^{r/7}.
$$
It enters with coefficient $-.4$, eventually overwhelming the unit origin, the exponentially small positive term and the cutoff error. Some frequency therefore violates positivity. The exponent is small but fixed. Even reducing the modulation by a subexponential factor cannot fix this at the same scale.

This argument tests the separable triple factors of B148. The actual remaining rows can correlate different left triples. A general pointwise bound would have to control those correlations, including possible cancellation in the translated test.

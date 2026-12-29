# B133 · Dense random maps lose exponentially on the heptagon quotient

[Spectral test](SPECTRAL_MASS.md) · [Pooled target](POOLS.md) · [Interval checks](../checks/loop_mass.py) · [Principal partition precedent](../../../05_exact_theta_stages/stage26_theta_c7/PLAN.md)

**Theorem.** For $k/m\to\rho$ and independent uniform entries of $H\in\mathbb F_7^{k\times 2m}$, with probability tending to one
$$\alpha/49^m\le .95^m.$$
Here conflicts are nonzero $d\in D^m$ with $Hd\in J^k$. This allows arbitrary nonlinear selection of surviving inputs after seeing the matrix. The standard off-diagonal product law gives an exponentially small negative-to-positive spectral norm ratio at order 12, yet the global ratios at orders 1 through 4 stay bounded below. See also [random perturbations of arbitrary matrices](NOISE.md). Neither result covers unperturbed B131 or arbitrary codes.

B132 changed the alphabet. We return to the actual quotient, dropping the assumption that variance or the first few moments detect the sign imbalance. The proof subtracts known positive peaks from a high even moment to exponential absolute precision.

## Normalization

Use $K,L,T$ from [B129](ANNEAL.md). Let $N=49^m$, $A=\sum K=(7/T)^3$, $B=\sum L=7/T$, $C=A^m(B/7)^k=T^{\rho m-k}=\exp(o(m))$. Set
$$
 a_d=1_{d\ne0}K^{\otimes m}(d)L^{\otimes k}(Hd),\qquad G=\widehat a .
$$
Transforms are sums with positive phases. $G$ is real and frequency norms below use counting measure. Write $U=\widehat K/A$, $W=\widehat L/B$, both nonnegative with maximum one. Define
$$
 T_s=(\sum K^s)(\sum L^s/7)^\rho,\quad
 Y_s=(\sum U^s)(\sum W^s)^\rho,\quad
 R_s=Y_s/49,\quad C_s=\max(T_s,R_s).
$$
Write $X\lesssim b^m$ for $X\le b^m\exp(o(m))$. The checker gives $T_2<.323$, $T_4<.085$, $Y_6<2.65$, $Y_{11}<1.39$. In particular $\mathbb E\sum a_d^s\le(\sum K^s)^m(\sum L^s/7)^k\lesssim T_s^m$.

For ambient frequencies $z=(x,j)$ define $p_z=U^{\otimes m}(x)W^{\otimes k}(j)$ and $\pi z=x+H^\top j$. Then
$$
 \mathbb E G(\pi z)=C p_z-(B/7)^k W^{\otimes k}(j),\qquad
 \operatorname{Var}G(\pi z)\le 6(\sum K^2)^m(\sum L^2/7)^k .
$$
Indeed the summands use independent uniform $Hd$ except on a common projective line. Group the six multiples and use Cauchy-Schwarz. In particular $G(0)/C\to1$ in probability.

## Loop counts

For even $q$ truncate $a$ by setting some entries to zero, symmetrically, obtaining $a'$ and $G'$. Orthogonality gives
$$
 \sum_\xi G'(\xi)^q=N\sum_{\sum d_i=0}\prod_{i=1}^q a'_{d_i}.
$$
Let $V\subseteq\mathbf1^\perp\subset\mathbb F_7^q$ be the span of the $2m$ scalar columns of the tuple of inputs. Every coordinate projection is nonzero for a contributing tuple. Each output column is independently uniform in $V$ conditional on the inputs. Drop truncation and relax exact span to containment **after** computing the expectation for the untruncated tuple. The contribution per span is at most
$$
 N A_V^m B_V^k,\qquad
 A_V=\sum_{x,y\in V}\prod_i K(x_i,y_i),\quad
 B_V=|V|^{-1}\sum_{x\in V}\prod_i L(x_i).
$$
For full rank $q-1$, Fourier inversion on the zero-sum constraint gives exactly the following upper bound, retaining finite $m,k$:
$$
 N A_{\mathbf1^\perp}^m B_{\mathbf1^\perp}^k=C^q\sum_z p_z^q. \tag{1}
$$

### Proper spans

View coordinates as linear forms on $V$. Project to a nonempty subset maximizing its size divided by its rank. Its size $s$ and rank $r$ satisfy $1\le r<s$ because of the zero-sum relation. Every other coordinate is nonzero on the kernel of the projection, since otherwise adjoining it increases the ratio. The kernel on the remaining coordinates is again zero-sum. Iterate. Both $A_V$ and $B_V$ are bounded above by products of the corresponding quantities of the projected pieces. Indeed every fiber in the remaining coordinates is a coset of the kernel. Its weight sum is maximal at the zero coset by nonnegative Fourier coefficients, also for two copies of the kernel in $A_V$. The normalization for $B_V$ factors.

On one projected piece every subset of $j$ coordinates has rank at least $jr/s$. Consequently some probability on bases has uniform inclusion probability $r/s$. For any linear objective sort coordinates by decreasing coefficient and take a greedy basis. Its intersection counts on each prefix equal prefix ranks, dominating the fractional vector on every prefix and tying the total. Summation by parts and separation prove convex hull membership.

Apply weighted Hölder over these bases to the product, raising each selected factor to $s/r$. Each basis is freely parametrized. This gives $A_V B_V^\rho\le T_{s/r}^r$ on this piece. Alternatively use Fourier inversion. The sums on the orthogonal space use factors $\widehat K$ with overall normalization $49^{-(s-r)}$ and $\widehat L/7$ with no further normalization. Complements of bases are dual bases. The same argument gives $R_{s/(s-r)}^{s-r}$ since $AB^\rho=7^\rho$. Use the smaller dimension $h=\min(r,s-r)$, giving $C_{s/h}^h$.

Thus we have a product of $b$ terms $C_{v_i}$ with $v_i\ge2$ and $\sum v_i=q$. Unless rank one or full rank, $b\ge2$. By log convexity (Hölder and maximum), moving all excess over two to one term gives
$$
 49 A_V B_V^\rho\le49 C_2^{b-1}C_{q+2-2b}.
$$
At $q=12$ this is below $.50$ for $2\le b\le6$. The number of spans is independent of $m$.

### Rank one

Use $a'_d=a_d1_{a_d\le .7^m}$ at $q=12$. Then $R=\sum(a_d-a'_d)$ satisfies $\mathbb E R\lesssim (T_4/.7^3)^m$. Each rank-one tuple consists of multiples of a common word. Hölder over that word and invariance of the summation domain under nonzero scaling bound the rank-one term by
$$
 N\,6^{11}\sum_d(a'_d)^{12}\le N\,6^{11}(.7)^{8m}\sum_d a_d^4 .
$$
Its expected exponential base is at most $49(.7)^8 T_4<.50$.

## Recovering the full-rank term on the positive side

Define $b_\xi=\sum_{\pi z=\xi}p_z^{q-1}$. Young's inequality gives
$$
 \sum_\xi (G'_+)^q\ge qC^{q-1}\sum_z p_z^{q-1}G'(\pi z)
 -(q-1)C^q\sum_\xi b_\xi^{q/(q-1)}. \tag{2}
$$
Raise the square of each $b_\xi$ to $q/(2q-2)\le1$ and use subadditivity. The diagonal gives $\sum p_z^q$. Distinct labels collide with probability at most $1/N$, so the expected second sum is at most $\sum p_z^q+(\sum p_z^{q/2})^2/N$. The first sum has expectation at least $C\sum p_z^q-((B/7)^k+\mathbb E R)\sum p_z^{q-1}$ by the mean formula.

At $q=12$ the resulting error bases are at most
$$
 Y_6^2/49,\qquad \max(T^{-\rho},T_4/.7^3)Y_{11},
$$
both below $.50$. Subtract (2) from the full-rank estimate (1) plus the proper-span errors. The leading terms cancel exactly, giving
$$\mathbb E\sum_\xi (G'_-(\xi))^{12}\lesssim (.50)^m.$$
With probability tending to one this sum is at most $.53^m$ and $R\le .30^m$. Thus $\|G_-\|_{12}\le .53^{m/12}+49^{m/12}.30^m$. The positive norm is at least $G(0)=(1+o(1))C$ with high probability. Since $.53<.95^{12}$, the [spectral inequality](SPECTRAL_MASS.md) proves the theorem. The minimum eigenvalue is also small enough after this moment argument.

## Why orders through four fail for the same law

Set $S=\sum a_d^2$. Its expectation is $((\sum K^2)^m-1)(\sum L^2/7)^k$ and its variance is at most $6\mathbb E\sum a_d^4$ by the projective-line argument. Since $T_4<T_2^2$, $S/\mathbb ES\to1$ in probability. In $N^{-1}\sum G^4$, paired tuples give $3S^2-3\sum a_d^4$ (intersections of two pairings have opposite pairs, with no triple intersection off zero). For nonpaired tuples the checker enumerates every span in $\mathbf1^\perp$ projecting nontrivially onto each coordinate, skipping planes imposing a pairing. All remaining 31 lines, 50 planes and the full space satisfy $A_V B_V^\rho<T_2^2$. Including extra paired lines in the upper bound is harmless. Hence $N^{-1}\sum G^4/S^2\to3$ in probability.

For uniform frequency measure, interpolation gives $\|G\|_1\ge\|G\|_2^3/\|G\|_4^2$. Each sign has half the first absolute moment because the mean is zero. Thus for every $1\le q\le4$ both signs have norms comparable to $\sqrt S$ simultaneously with high probability. This limits the global norm ratio at those orders. Localized tests remain distinct.

## Simultaneous stability against adaptive repair

On the same high-probability event, replace $H(x)$ by $H(x)+g(x)$ for any function with at most $R$ distinct values, even one chosen after seeing $H$. Within each value class the output differences are unchanged. Consequently the surviving fraction is at most $R\cdot .95^m$, simultaneously for all such functions. In particular a linear perturbation of rank $b$ costs at most $7^b$ in this inequality. Achieving subexponential loss requires
$$b/m\ge \log_7(1/.95)-o(1).$$
The same counting applies to appended repair letters by partitioning on their joint value.

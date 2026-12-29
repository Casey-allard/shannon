# Winding on the edges actually used

[Criterion and constants](WINDING.md) · [Rational checks](../checks/gauges.py)

WINDING used cancellation on the full support, which need not survive removing edges. Instead average over independent choices of harmonic **before** removing edges. Positivity then lets us test any selected shell, even when the phases depend on whole words. This goes beyond the positive translation comparison in B168 by allowing endpoint information.

## What two endpoints can infer

Use the notation of WINDING. In a shell graph of minimum degree at least $\exp(hn-o(n))$, sample a uniform edge. In representatives from 0 to 6 let
$$
 R=(d-y+x)/7\pmod 7.
$$
Each entry records a crossing of the cut between 6 and 0. For **every** pair of functions $F:C\to\mathbb F_7^n,G:D\to\mathbb F_7^n$ put $H=R+F(x)-G(y)$. Then
$$
 \max_v\Pr(H=v)\le\exp(-.00049n+o(n)).
$$
This also covers a list of subexponentially many pairs of functions by a union bound. The functions can incorporate the entire known graph. They cannot take the opposite endpoint as an extra input.

Write $\beta=2\pi/49$, $m=(a,b,b,a)$ on jumps 2 through 5 and zero elsewhere. Take the product over sites of
$$
 (1-c)J(d_i)+c\,m(d_i)\cos(2\pi H_i/7),\qquad c=.517.
$$
Set it to zero off the allowed support. Its operator norm between the two codes is at most one. Indeed choose independent signs $\sigma_i=0,1,-1$ with probabilities $1-c,c/2,c/2$. The product is the expectation of the corresponding tensor of $J,M,\bar M$ from WINDING with diagonal unitary factors on both sides, since the angle is $\beta d_i$ plus endpoint phases. Each tensor has norm at most one by the Fourier majorants and separation. Every averaged factor is nonnegative since $1-c>cq\,a/a_0$ and $a/a_0>b/b_0$. Thus the sum on **any** selected edges is at most $\sqrt{|C||D|}$ by testing normalized indicators. On $H=0$ the log weight per site relative to the shell is
$$
 p\log(1-c+c\,a/a_0)+(1-p)\log(1-c+c\,b/b_0)+O(1/n)>.00049
$$
for large lengths. Use the edge count in WINDING and absorb $v$ into $G$ to conclude.

Even $\Pr(|\mathrm{supp}\,H|\le .00054n)$ is exponentially small. For small fixed $c>0$ the log ratio per site on this event is at least
$$
 c\left[\frac{a+b}{a_0+b_0}-1-.00054(1+q)a/a_0\right]-O(c^2+1/n)
$$
with positive bracket, by Taylor expansion with bounded coefficients. For arbitrary real endpoint corrections to the integer jump, use the angle $\beta(d_i+f_i(x)-g_i(y))$ and $c\le .45$. The same conclusion holds for mean squared corrected jump at most .124 by $\cos t\ge1-t^2/2$, replacing the loss in the bracket by $.124\beta^2 a/(2a_0)$. In both cases it is the small mixing probability that varies. A small phase perturbation by itself need not give a gain.

## Excluding whole subspaces

On the regularized witnesses of WINDING, for each fixed
$$
 \rho<-\log_7(1-c)=.37398\ldots,\qquad c=.517,
$$
**every** affine subspace of dimension at most $\rho n$ contains $H$ with probability at most $\exp(-\delta_\rho n)$ for some $\delta_\rho>0$. This holds after arbitrary thinning retaining the target minimum degree. Independent review suggested conditioning the signs. The argument below also controls the mass rather than just the span.

Translate to a linear space $W$ and condition on $\sigma\in W^\perp$. The conditional average still has norm at most one. It remains nonnegative on **all** pairs. Before division by the conditioning probability, insert the indicator by averaging $\exp(2\pi i\sigma\cdot w/7)$ over $w\in W$. This averages the earlier nonnegative products with $H$ shifted by $w$. The probability of conditioning is at least $7^{-\dim W}$ since each sign characteristic function $1-c+c\cos(2\pi w_i/7)$ is nonnegative and the zero term is one. Meanwhile
$$
 \Pr(|\mathrm{supp}\,\sigma|\le\eta n)
 \le (1-c)^n\exp(n[h_2(\eta)+\eta|\log(c/(1-c))|]+o(n))
$$
for small $\eta>0$. Hence with conditional probability tending to one at least $\eta n$ sites are active, choosing $\eta$ small depending on $\rho$.

On $H\in W$ all selected phases cancel exactly for every conditioned sign. For each support of size at least $\eta n$, the fraction of all edges with outer fraction below $1/4$ there is at most $\exp(-c_\eta n)$ by WINDING. On the rest the relative gain is at least $1.00025^{\eta n}$. Average in this order, with no union over supports. The indicator test thus bounds the desired probability by
$\exp(-c_\eta n)+\exp(-\eta n\log(1.00025)+o(n))$.

## Short closed walks inside the selected graph

For any fixed $\epsilon>0$, cover each side with at most $\exp(\epsilon n+o(n))$ balls of bounded radius. Indeed iterate the neighborhood expansion in WINDING from each vertex for $k$ steps with $(1-11/144)^k\log T<\epsilon$. The radius $k$ balls have size at least $T^n e^{-\epsilon n-o(n)}$. A maximal disjoint family on each side covers that side at radius $2k$ by the triangle inequality.

Assign a center and a fixed path to every vertex. For each occupied pair of centers choose one reference edge between their classes. Close the sampled edge by the two paths to its centers and the reverse reference route through those centers. This is a walk of length at most $8k+2$. Its winding modulo seven equals $H$ for the signed path sums of carries as endpoint corrections, minus a constant for the center pair. This follows by telescoping all ordinary differences. For a given subspace apply the preceding bounds and sum over at most $\exp(2\epsilon n+o(n))$ pairs. Choose $2\epsilon<\delta_\rho$ on regularized graphs, or $2\epsilon<.00049$ for atoms on arbitrary witnesses. Thus even these bounded length walks have exponentially small concentration in the respective tests. Their law is induced by one uniform selected edge and the fixed routes. It differs from the weighted trace law in WINDING.

## Casey’s ten squares pass even the subspace test

Take $n=2m$ and both sides equal to the $m$-fold product of the ten squares. Use uniform shell edges. The vertex count $10^m$ precludes the target by WINDING. Nevertheless **all the discrete prediction bounds above hold**, for arbitrary functions of the entire endpoints.

The 26 ordered one-block allowed pairs have outer-count polynomial $10+14z+2z^2$. Sample independent blocks with probability proportional to $z^k$ per pair of count $k$. For the unique tilt $z_*$ giving mean $2p$ (the derivative in log tilt is the positive variance), conditioning the total on $\lfloor pn\rfloor$ costs $\exp(o(n))$ and gives the desired law. Indeed round the three expected counts, fixing count two first and then count one to hit the total. Stirling gives the claim. For estimates use rational $z=.62130$. Since $z<z_*<.62131$, changing back to $z_*$ costs at most $1.00004^m$ in probability.

At rational tilt let $P$ be the row transition matrix, reversible with stationary distribution the first endpoint marginal. Multiply each entry by the character of the two carries indexed by $\ell\in\mathbb F_7^2$. Each nontrivial twisted matrix has stationary $L^2$ norm at most .998. Indeed reverse carries sum to $(1,1)$, so the adjoint is a unit scalar times the matrix. Its norm equals its spectral radius. The [checker](../checks/gauges.py) bounds the induced infinity norm of its 1024th power by $.998^{1024}$ via ten fixed-point squarings, enclosing truncation errors at every step. Run from the campaign with python3 -B checks/gauges.py.

Consequently $|\mathbb E\exp(2\pi i\ell\cdot H/7)|$ on the product is at most $.998^b\le .999^{|\mathrm{supp}\,\ell|}$ for $b$ nonzero blocks. The two endpoint functions only contribute unit vectors to the tensor operator test. For a space of dimension $r$ average this estimate over its annihilator. On $n-r$ pivot sites the characters are independent uniform. Dropping the rest bounds the shell probability of any coset by
$$
 e^{o(n)}1.00004^{n/2}(1-.006/7)^{n-r}.
$$
This beats the atom exponent .00049 and is exponentially small even at $r=.374n$. For the Hamming test average over independent characters, each zero with probability $1/2$ and uniform otherwise. This bounds $\mathbb E 2^{-|\mathrm{supp}\,H|}$ by $e^{o(n)}1.00004^{n/2}(1-.003/7)^n$ on the shell. Multiplication by $2^{.00054n}$ retains exponential decay.

Thus the selected-edge tests exclude many locally coordinated models, but they are compatible with a product of small packings. The control concerns uniform edge statistics, without any assertion of high minimum degree or neighborhood expansion. The seven-specific multiplier and exponents give no exclusion on pentagons, keyed flats, W32.3 or Haemers. The unresolved issue is the simultaneous cost of high degree and phase dispersion.

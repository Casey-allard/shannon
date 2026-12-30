# Removing the single-displacement Fourier spike

[Pinned square](PINNED_SQUARE.md#a-stronger-requirement-for-the-repaired-triple)
forces a large fourth density for two particular choices of triples.
We change the triples too. One distribution meets the earlier
[affine localizers](LOCALIZERS.md) through four vertices at root
rate T, with bounded fourth density, while suppressing **every**
single-displacement, nonconstant Fourier coefficient in that
argument below its exponential threshold. We do not prove full
PSD. The cycle repair and this construction use different laws.

## Cutoff

Use G, H, N, q, $\eta$ from [Cycle extension](CYCLE_EXTENSION.md).
Take $b=.548$, so $Tb^2<1$. For fixed x,y form $Q_{xy}(z)$
from the Fourier expansion in z of $G(x-z)G(y-z)$ by retaining
only **nonconstant** terms with coefficient magnitude above $b^n$.
This is real by conjugation symmetry. Simultaneously
$$
 \|Q\|_\infty\le .781^n,\qquad
 \|Q\|_2\le .297^n,\qquad
 \mathbb E_z |Q_{xz}(y)|\le .222^n.
$$
The middle bound holds with any one variable fixed by translation
invariance, taking the norm over the other two.
Let $a_{jt}$ be the absolute normalized Fourier coefficient
at t of $g(v)g(v-j)$ on the seven-cycle. A retained magnitude u
obeys $u\le u^5/b^{4n}$. Thus the absolute coefficient sum is
bounded by a product of $L_j=\sum_t a_{jt}^5/b^4$ over the
displacement digits j. The [rational verifier](../checks/cycle_extension.py)
gives $\max L_j<.781$, mean below .222, and
$\sum_{j,t}a_{jt}^{10}/(7b^8)<.297^2$. Apply Parseval for the
middle bound.

## Construction

Use the ordered four-word density proportional to
$$
 \prod_{i<j} H_{ij}
 \prod_{|J|=3}\left(1-
 \sum_{\{i,j\}\subset J}\frac{Q_{ij}(k)}{H_{ik}H_{jk}}
 \right),
$$
where in each summand k is the third vertex in J. Set this to zero
before division on forbidden tuples. Nonzero denominators are
bounded below by an absolute constant. Thus the density has the
same support and changes the product by a relative $O(.781^n)$.
Use the same ordered marginal rule with falling factorials.

Fix allowed x,y. Let W(z) be $H_{xz}H_{yz}$ times the triangle
factor at x,y,z, zero outside its support. The unnormalized joint
density for the two remaining words z,w is
$$
 H_{xy} W(z)W(w)H_{zw}+E(z,w),\qquad \|E\|_2=O(.297^n).
$$
Every omitted term includes some Q on a triangle with just
one pinned vertex and all other factors bounded. Also
$\|W-1\|_2=O(\eta^{n/2}+.781^n)$ and W is bounded below by
a positive constant on allowed z. Its nonconstant Fourier coefficients
are $O(b^n)$. The two linear G terms cost $1/q$ each,
and subtracting $Q_{xy}$ from their product leaves the desired
cutoff. Removing this subtraction on forbidden z costs at most
$2(.781\cdot3/7)^n$. The other two Q terms with bounded multipliers
cost $O(.222^n)$ by the final estimate above.

After integration in w the main term is
$H_{xy}W(z)(\mathbb EW-(G*W)(z))$. The convolution costs
$O(1/q)$ in $L^2$ and the normalizer tends to one. Therefore for
every x,y and nonconstant character $\chi$,
$$
 |\mathbb E_z D_3(x,y,z)\chi(z)|=O(.548^n).
$$
In particular (3) of Pinned square no longer holds with its
$\eta^n$ main term. In the mixed Cauchy test against any such
unit character at one displacement, the contribution on the scale
of (2) from this coefficient is at most $O(k b^{2n})=o(1)$
when the linear square has size bounded below by a constant times k.

## Local checks

Choose $k=\lfloor q/C_0\rfloor$ for a sufficiently large absolute
constant $C_0$. The size equations, nonnegativity of literal
probabilities and support follow as in Localizers since positive
marginal densities are bounded above and below on their support.
Given two positive pins the displayed decomposition yields a
rank-one positive term, a negative contribution bounded in norm by
$O(1/q)$ by G convolution, and an $O(.297^n)$ error. Restrict free
variables to the allowed support where their normalized marginal
density is bounded below. The diagonal term of size $k-2$ then
dominates the possible negative part multiplied by $(k-2)(k-3)$.
With fewer pins average the same ordered pair inequality over
additional pins, comparing to the conditional diagonal marginal
before averaging. The lower bound retains a constant fraction of
the diagonal including with no pins. Every unit linear character
therefore has second moment at least a constant times k.

For positive pins A and negative pins B with $|A|+|B|\le2$, write
$W_A$ for the product of H from A to a free point. Remove constants
by exact cardinality as in [Localizers](LOCALIZERS.md#conditioning-on-an-arbitrary-bit-pattern).
Use the actual signed-condition mean to center f and zero f on
the pins. Put $V=\mathbb E W_A f^2$. The signed marginal density
is $W_A(1+O(\eta^{n/2}+.781^n+k/N))$ on unpinned sites by the
uniform relative perturbation and inclusion-exclusion. For every
nonempty correction term with additional positive pins from B,
condition further to two positive pins. W there differs from
$W_A$ in weighted mean against f by
$O((\eta^{n/2}+.781^n)\sqrt V)$ by Cauchy–Schwarz on the support
of $W_A$. The rank-one contribution is therefore
$O((\eta^n+.781^{2n}+(k/N)^2)V)$. The remaining operator costs
$O((q^{-1}+.297^n)V)$. Including the diagonal and the extra
pin probability $O(k/N)$ gives a total relative error
$$
 O\left(k/N+(k^2/N)(\eta^n+.781^{2n}+(k/N)^2+1/q+.297^n)\right)=o(1).
$$
This uses $T^2(.781)^2<7$ and $T^4<7^3$.
These conditional tests leave the
[simultaneous pair variance requirement](PINNED_SQUARE.md#exact-test-for-arbitrary-pair-data)
open.

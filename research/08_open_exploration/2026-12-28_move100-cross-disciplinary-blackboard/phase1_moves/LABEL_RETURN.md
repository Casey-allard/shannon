# Can flatness alone produce informative labels?

Use natural logs, $t=\log\vartheta(C_7)$, $b=\log(7/3)$ and the product
noise W with weights proportional to $(1,2\cos(\pi/7),1)$ on steps
$(-1,0,1)$. Write $Y\sim W_X$. For a separated input law P put
$\Delta_P=nt-H(P)$ and $d_P=n\log7-H(WP)$.
[Edge survival](EDGE_SURVIVAL.md#improving-the-transfer-exponent)
with zero channel divergence gives $d_P\le11\Delta_P/12$.
Condition on a deterministic label J of X. Averaging adds $H(J)$ to
the input deficit and $I(J;Y)$ to the output deficit. Hence
$$
 H(J)-12H(J\mid Y)\le11\Delta_P-12d_P.
$$
In particular $H(J)-15H(J\mid Y)\le11\Delta_P$.
The [previous test](NOISY_LABELS.md) sought a surplus above $14csn$
for $c>.415396$ at small bias exponent s.

We now remove the additive deficit for a particular reference law.
The key change from a spectral gap argument is to control the worst
return probability, which also controls concentrated test functions.

## Posterior returns

Let U be uniform on M distinct inputs. Define $Af=E[f(X)\mid Y]$
from U to WU, omitting null outputs. Let $\Pi$ take the uniform mean,
$Z=K-\Pi$, where
$$
 K=A^*A,\qquad K_{ij}=\sum_y W_i(y)W_j(y)/\sum_x W_x(y).
$$
This is a positive semidefinite stochastic matrix preserving U.
For integer $\ell>1$ suppose
$$
 D_* = M\max_i(K^\ell)_{ii}-1\le ((\ell-1)/(\ell+1))^\ell.
$$
Then every law Q on these inputs satisfies
$$
 D(WQ\Vert WU)\le(1-1/\ell)D(Q\Vert U).                    \tag{1}
$$

Indeed, use $Z^{\ell z/2}$ on the strip from zero to one, identically
zero on the kernel. At real part zero the $2\to2$ norm is at most one.
At real part one the squared $2\to\infty$ norm is $D_*$, by multiplying
by the adjoint and using $Z^\ell=K^\ell-\Pi$ with uniform input norms.
[Stein interpolation, Lecture 10](https://www.mat.tuhh.de/veranstaltungen/isem18/pdf/LectureNotes.pdf#page=115)
at $1/\ell$ gives
$\|Z^{1/2}\|_{2\to q}^2\le D_*^{1/\ell}\le1/(q-1)$,
$q=2\ell/(\ell-1)$. On centered outputs $A^*$ factors as a Hilbert
space contraction followed by $Z^{1/2}$ by polar decomposition.
For real centered g the [Clues inequality](CLUES.md#proof)
$\|a+g\|_q^2\le a^2+(q-1)\|g\|_q^2$ therefore gives
$\|A^*\|_{2\to q}\le1$ including constants. Positivity extends this
to complex functions by taking moduli.

Dualize and interpolate with $1\to1$ by Riesz–Thorin to get
$\|Af\|_v\le\|f\|_u$ for
$1/u=1-\theta/q$, $1/v=1-\theta/2$, $0\le\theta\le1$.
For a density f the log norm derivative in the exponent at one is
$E[f\log f]$, including zeros by continuity. Differentiate at zero
in theta with $f=Q/U$ to obtain (1). It holds on arbitrary products
with product reference and correlated Q. Apply the chain rule to the
outputs, condition further on earlier inputs by convexity, then use
(1) and the input chain rule. Translations and permutations preserve it.

## A nonlinear example and all its products

For the [367 words](../../../../external/c7_proof_bundle/certificates/witness_k5_367.json)
and $\ell=12$, the [integer check](../checks/label_return.py) gives
$$
 D_*\le244856865/2147483648<(11/13)^{12}.
$$
It tests separation and enumerates all $367\cdot243$ incidences at
16807 outputs. It brackets the largest root of $x^3-x^2-2x+1$
(the double cosine by the seventh roots of unity) between consecutive
multiples of $10^{-12}$ above 1.8 where the polynomial increases.
It rounds each positive summand up at scale $2^{31}$ using upper
numerators and lower denominators. Nonnegative matrix multiplication
and upward rounding preserve domination. Python integer row sums
bound each dot product plus rounding below $2^{64}$ before each multiply.

Place L translated, coordinate-permuted products of m such blocks and
h fixed symbols in $n=5m+h$ positions. Let X be uniform on **any**
nonempty separated subset of the union, of size N. Assign each word
to a containing placement I by any deterministic rule. Then
$$
 H(J)-15H(J\mid Y)\le H(J)-12H(J\mid Y)
 \le H(I)+11\log(L367^m/N).                                \tag{2}
$$
Indeed, given I the fixed positions carry independent noise. Average
(1) over $(I,J)$ using each original product reference. The left side
of (1) averages to at least $I(J;Y\mid I)$ by the divergence chain
rule. The input divergence averages to
$m\log367-\log N+H(I)+H(J\mid I)$.
Use $H(I)\le\log L$, $H(J)\le H(I)+H(J\mid I)$ and condition the
noise entropy $H(J\mid Y)$ further on I. No independence of retained
blocks was assumed.

For fixed $0<s<b/2$ take $h/n\to2s/b$. Apply [Priority](PRIORITY.md)
to one point in h positions, giving $L=\exp(2sn+o(n))$ separated
headers of bias at most $\exp(-sn+o(n))$. Append a fresh independent
uniform translate of the product to each header. For every frequency
nonzero on the body the normalized sum averages L independent centered
complex numbers of modulus at most one. Hoeffding on both components
and union over $7^n$ modes gives simultaneous $O(\sqrt{n/L})$.
Thus actual flat codes of log rate
$(1-2s/b)(\log367)/5+2s$ have every surplus at most $2sn+o(n)$.
This defeats the proposed universal label guarantee. Their limiting
root as s decreases is about 3.257866, below Ocean. A hypothesis
requiring rates approaching t could exclude these examples.

Under the hypothesis $\Theta=T$ itself, [Tree padding](TREE_PADDING.md)
with singleton seeds has $H(I)\le bpn+o(n)$ and
$N\ge\exp(bpn+(n-h)t-o(n))$. Here the retained body conditional on I
has mean deficit $(n-h)t-\log N+H(I)=o(n)$. Apply the opening inequality
to each body to bound even the 12 surplus by $bpn+o(n)$ at
$s=(1-\epsilon/2)bp$ for small fixed positive epsilon and sufficiently
small p. This is conditional and does not decide equality.

# Repairing all centered pair squares, then failing a mixed square

[Pair square](PAIR_SQUARE.md) found an exponentially negative square
and repaired the marked span. We remove the choice of markers.
A single repair works on **all** pair functions centered in each
row for the reference weight H. It respects support, nonnegativity,
cardinality, repeated indices and permutation symmetry. [The mixed
test](PINNED_SQUARE.md) proves the resulting degree-four moment
matrix still fails PSD. The obstruction there holds for every
triple with the given pair data if these centered pair variances
remain small. We need a positive covariance of exponential relative
size, not merely elimination of negative eigenvalues.

Use $N=7^n$, $q=T^n$, $s=\cos(\pi/7)$, $u=1/(2s)$ and
$g=(1,1,1/s-2s,4s^2-3,4s^2-3,1/s-2s,1)$. Write $G=g^{\otimes n}$
on differences and $H=1-G$. All norms and integrals use uniform
probability. As in [Tracial](TRACIAL.md), G has convolution norm
$1/q$, $|G|\le1$, mean $1/q$, mean square $\eta^n$ with
$\eta=7^{-1}\sum g^2=0.582826\ldots$. H is zero exactly on
confusable pairs, including equal words, and otherwise bounded
above and below by absolute positive constants.

## Statement

Expand the unnormalized ordered four-word density
$D^0=\prod_{i<j}H_{ij}$ over edge sets F of the complete graph
on four vertices. Write $B_F=\prod_{ij\in F}g(x_i-x_j)$ on
one coordinate. The term for F is $(-1)^{|F|}B_F^{\otimes n}$.
Keep every term except the three four-cycles, six graphs with
five edges, and the complete graph. Call their removed sum U.
There is a replacement Z with
$$
 \|Z-U\|_\infty=o(1),\qquad Z-U=0\text{ whenever any pair is confusable},
 \qquad \|Z\|_{ij|kl}\le e^{o(n)}q^{-2}
$$
on all three pair flattenings, with operator norms between uniform
$L^2$ spaces. Z can be averaged over common translations, sites
and word permutations. Thus $D=D^0-U+Z$ is nonnegative for large n
and has the same zeros. Its total mass tends to one by the norm
bound and the expansion (each nonempty graph has mean tending
to zero by bounding by one absolute edge). Normalize to probability.
Take moments through degree four as in [Localizers](LOCALIZERS.md)
from the ordered marginals times falling factorials of k.
This always satisfies the size equations. Fixed literal probabilities
are nonnegative for large n since on supported tuples the densities
are bounded above and below and $k/N\to0$.

## One-coordinate certificates

Call a tensor good if all three cut norms are at most $T^{-2}$
and all entries have absolute value at most one. A face e specifies
two letters differing by zero or one in cyclic distance. For every
removed graph F and edge e in it such that $F-e$ contains no
four-cycle, there exists a good tensor agreeing with $B_F$ on
that face and of absolute value strictly below one off the set
$B_F=1$. Indeed F is a cycle or a cycle plus one chord. Its chosen
edge must be a cycle edge. Up to relabeling e is ac and
$$
 B_F=g_{ac}g_{ad}g_{bc}g_{bd}g_{ab}^\ell,\qquad \ell=0,1.
$$
[Integer certificate](../checks/cycle_extension.py) supplies both
extensions. The two tables give proposed off-face rows ac, with
a translated to zero. Project each such row perpendicular to
$v_{bd}$ where $v=(1,u,0,0,0,0,u)$. Keep on-face entries unchanged.
In cut ac versus bd this leaves the singular pair v on each side
with unnormalized singular value $(1+2u)^2=49/T^2$.
Indeed unnormalized convolution gives $g*v=(1+2u)v$ and
$gv=v$ pointwise. Sum first over d in the right multiplication
and first over c in the left multiplication. The optional factor
$g_{ab}$ acts as one on the resulting support.

The verifier removes this rank-one component on that cut, then
checks all three residual norms by positive leading principal
minors of the scaled identity minus a Gram matrix. For clarity
about exactness, $s$ lies between the rational s in the checker
and that number plus $10^{-18}$ by the cubic and monotonicity
on $[0.9,1]$. Each g and v entry has derivative bounded by 10
there. On this bracket the entries have absolute value at most
two. Each projection denominator is at least seven, its derivative
bounded by 1960, and the numerator in the off-face projection
by 98 with derivative at most 490. The product and quotient
rules bound all final entry derivatives, including the removed
rank-one term, by $10^7$. Rounding to millionths thus costs less
than $10^{-6}$ per entry, or $49\cdot10^{-6}$ in unnormalized
operator norm. All free entries have absolute value below .97.
The exact face entries of magnitude one are precisely where
$B_F=1$. For the complete graph no face extension is needed.
A good tensor agreeing on its unit entries and strictly inside
the unit disk elsewhere is the average of the three cycle
extensions, one per cycle. Their unit sets intersect in exactly
the complete graph's unit set.

## Gluing support without losing the three norm bounds

Use the commutative graded algebra of symmetric tensors, with
multiplication by tensoring and averaging over placements of
the sites. Both the entry supremum and each normalized cut norm
are submultiplicative. Restriction to words lying on one fixed
face at every site is a homomorphism. Write $[A]=(1-zA)^{-1}$
for the formal series of tensor powers of a one-site tensor.
Include the degree-zero terms. Put
$$
 U(z)=\sum_{F\ {\rm removed}}(-1)^{|F|}[B_F].
$$
On face e the terms indexed by F and $F\cup\{e\}$ cancel whenever
both are removed and e is absent from F. Each surviving term has
the good extension proved above. Form a denominator D(z) multiplying
$1-zA$ for **all** these extensions over all six faces.
On each face $D(z)U(z)$ is a polynomial of degree at most
$\deg D$. Let P be its truncation through that degree with
coefficients on the full alphabet. Thus $P/D$ agrees with U on
each face. Its coefficients have all three norms at most
$\operatorname{poly}(n)q^{-2}$ by expanding the fixed number of
good geometric series. This step alone need not give nonnegativity.

Put $J(z)=\prod_{F\ {\rm removed}}(1-zB_F)$. The polynomial
$R=J(DU-P)$ has every coefficient vanishing on all six faces.
The exact missing term is $R/(DJ)$. We approximate its coefficients
in supremum norm while keeping this factor R and paying
$e^{o(n)}q^{-2}$ in each operator norm.

For each removed B choose its good tensor A agreeing at all
unit entries and strict elsewhere as above. There is a fixed
complex neighborhood of $[0,1]$ on which $A+w(B-A)$ is
entrywise bounded in modulus by one. Indeed the nonconstant
entries have uniform strict slack on the segment. For $0<a<1$
sufficiently close to one,
$$
 \psi(t)=\frac{-\log(1-at)}{-\log(1-a)}
$$
maps the disk $|t|\le(1+a)/(2a)>1$ into that neighborhood, with
$\psi(0)=0,\psi(1)=1$. The real numerator lies between
$-\log2$ and $-\log(1-a)+\log2$, and imaginary part is bounded
by $\pi/2$ in modulus. For every $0\le j\le n$, approximate
$B^{\otimes j}$ by the Taylor polynomial at zero evaluated at
one of
$$
 (A+\psi(t)(B-A))^{\otimes j}.
$$
Cauchy's estimate gives entry error $O(n^{-K})$ at degree
$O_K(\log n)$ for any fixed K. All terms use at most that many
factors $B-A$ since $\psi(0)=0$. Expanding binomially gives
operator norm $T^{-2j}\exp(O_K(\log^2 n))$ in each cut:
choose the exceptional positions in at most $n^{O_K(\log n)}$
ways, and Taylor coefficients of $\psi^i$ on the unit circle
are bounded by a constant to the power i.

Use these approximations in each inverse factor of J in
$R/(DJ)$ through degree n, keeping R unchanged. Only polynomially
many products contribute, each with bounded entry norm and fixed
number of factors. Choose K larger than this polynomial degree
plus two. The resulting degree n error tends uniformly to zero,
is identically zero on every face, and the approximant has
cut norms at most $e^{o(n)}q^{-2}$. Add it to the coefficient of
$P/D$ to obtain Z. In particular no single-site numerical optimum
is exponentiated with an unverified rounding error.

## All centered pair squares

Let f be symmetric, zero outside separated pairs, and
$\mathbb E_y H(x-y)f(x,y)=0$ for every x. Write
$P_f=\sum_{x\ne y} f(x,y) X_x X_y$. In the formal second moment
the ordered four-, three- and two-distinct terms are respectively
$$
 (k)_4 E_4 f_{12}f_{34},\qquad 4(k)_3 E_3 f_{12}f_{13},\qquad
 2(k)_2 E_2 f_{12}^2.
$$
Here the E's use the normalized marginals. The last expectation
is between constant multiples of $\|f\|_2^2$ by the pointwise
bounds on supported entries and the density of allowed completions.

For the first, classify retained graphs by edges between 12 and
34. If some vertex has no cross edge, toggling its internal edge
cannot create a four-cycle. Sum that edge to H and use centering.
Otherwise the cross edges are a matching or a three-edge path.
With the internal factors absorbed in the pair functions, a
matching gives two G convolutions. For a path integrate the
opposite leaves, one in each pair, then bound the middle edge
by one and use Cauchy–Schwarz. Both estimates cost at most
$q^{-2}\|f\|_2^2$ per term. Z adds at most $e^{o(n)}$ times that.

For the second expectation, if 23 occurs, fix 1 and 4 and use
the G convolution on 2 and 3, costing at most $q^{-1}\|f\|_2^2$.
Without 23, if both 24 and 34 occur, integrate 2 and 3 at fixed
1 and apply Cauchy–Schwarz in 4 after both convolutions. Otherwise
one of 2 and 3 can have only the edge to 1, so summing its two
possibilities gives zero by centering. For Z use the cut 12 versus
34. Expand over the pinned value x of site 1, testing against
$\mathbf1_{1=x} f_{12}$ and $f(x,3)$. The sum of the norm products
is $\sqrt N\|f\|_2^2$, and $\sqrt N<q$. Therefore the first two
expectations are bounded in absolute value by
$e^{o(n)}\|f\|_2^2/q^2$ and $e^{o(n)}\|f\|_2^2/q$ respectively.

Taking $k=\lfloor q\exp(-n^{2/3})\rfloor$ absorbs the polynomial
and $\exp(O(\log^2 n))$ errors. Thus
$\mathcal E P_f^2\asymp k^2\|f\|_2^2$ uniformly on this entire
space. A code gives nonnegative squares of arbitrary polynomials,
including on the pentagon and its nonlinear examples. The stronger
upper estimate here turns out to be incompatible with that requirement.

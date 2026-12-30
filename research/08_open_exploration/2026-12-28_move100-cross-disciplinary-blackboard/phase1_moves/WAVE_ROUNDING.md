# What the fractional wave can and cannot supply

B51 allows autocorrelation data without a common nonnegative realization.
We strengthen that test to consistent actual subset laws on every small set of
vertices. In the opposite direction we construct genuine weights using a
Gaussian wave with the same correlation and allow an entire neighborhood
to choose each weight. Both tests have an exponential-scale answer.

## The local laws

Write $H=\{x\in\mathbb Z_7^n:\sum x_i=0\}$, $N=7^{n-1}$,
$u=1/(2\cos(\pi/7))$, $T=7/(1+2u)$ and
$$
 \psi(a)=(1+2u\cos(6\pi a/7))/(1+2u),\qquad
 R(x,y)=\prod_i\psi(x_i-y_i).
$$
The one-site frequencies are $0,\pm3$ with positive weights. Thus R is PSD,
nonnegative, diagonal one and zero on distinct hard conflicts. Its row sum
on H is $S=T^n(1+2u^n)/7$ by the seven-character sum filter.

For any integer $2\le k=e^{o(n)}$ put $B=(1-1/k)I+R/k$, $s=1+(S-1)/k$,
$q=s/N$. Give every vertex inclusion probability q and every distinct pair
joint inclusion probability $qB_{xy}$. All joint inclusions of three or more
are zero. On **every** set of at most k vertices these are consistent
probability laws on separated subsets. Assign each exact pair its joint mass,
each singleton its remaining marginal (nonnegative by the row bound), and
the empty set the remainder (nonnegative since $kq<1$ eventually).
Inclusion-exclusion ensures agreement on overlaps. The full covariance
$qB-q^2J$ is PSD by the row sum. The apparent size $s=T^{n-o(n)}$
even passes the global zero variance test for size. Yet these laws for
$k\ge3$ cannot extend globally since triples never occur. In particular
they fail the summed triple identities for fixed size. The obstruction
applies to this precise relaxation, including all signed pair-energy
tests computed from B, **not** a full higher moment hierarchy.

## A wave with genuine local decisions

Take a real centered Gaussian field on the whole torus with covariance R.
At each $x\in H$ use the same predetermined measurable finite nonnegative
function of the ordered field values $G(x+h)$ for all offsets of Hamming
weight at most $r=\lfloor n/2500\rfloor$. The function may change with n.
With probability tending to one, whenever these weights have positive sum,
their normalization p satisfies
$$
 p^t (I+A)^{\otimes n}p\ \ge\ (1-o(1))(3/7)^n .
$$
Here A is cycle adjacency. This is sharp to first order by constant weights.
It excludes even a linear radius of neighbor awareness in this model from
reaching the elementary $3^n$ code rate. It does not address conditioning
on rare success, global selection, or a fixed-amplitude random phase field.

### Decoupling without inverting a singular patch

Represent the field by a standard Gaussian vector paired with tensor
products of unit vectors $v_a$ with Gram matrix $\psi(a-b)$. Complete
$v_{x_i}$ to an orthonormal basis at each site. A patch at x is measurable
from at most $L=\sum_{j\le r}\binom nj6^j$ orthogonal Gaussian coordinates,
using basis tensors with at most r changes. For centers at Hamming distance
at least $n/20$, cross entries between these bases are at most
$0.81^{n/20-2r}$ since $\max_{a\ne0}|\psi(a)|<0.81$.

For up to four such mutually distant centers the joint covariance differs
from identity in operator norm by at most $4L\cdot0.81^{n/20-2r}$.
On the box of coordinate magnitudes at most n the Gaussian log density
ratio to independence is $O(n^2 L^2 0.81^{n/20-2r})$ by the eigenvalue
bounds on determinant and inverse. This is exponentially small since
$L\le e^{.0043n}$ and $.0086+.0492\log(.81)<0$.
The complement has probability at most $8L e^{-n^2/2}$ under either law.
Consequently any specified events of probability at least $3.1^{-n}$ each
factor to relative error exponentially small. Independent random labels for
ties are allowed.

### Rare levels and conflicts

Use ordered hard conflicts within H with endpoints at distance at least
$n/20$. This regular graph has degree $D\sim3^n/7$ by the sum filter
(the six nontrivial multipliers have modulus less than 3), since the
discarded ball has size $V\le e^{.289n}$ by the binomial entropy bound.
Rank weights in decreasing order by their common marginal, splitting atoms
with independent uniform labels. Each vertex has a uniform rank on [0,1].
For level probabilities $a,b\ge 3.1^{-n}$ count edges with first rank
at most a and second at most b. Their expected count is
$(1+o(1))NDab$ with exponentially small relative error.

For two independent uniform ordered edges mark cross pairs closer than
$n/20$. With none marked the four events factor. If all marks meet one
vertex, discard that event and factor the other three. The relative
second moment contribution is at most $(1+o(1))4(V/N)3.1^n$.
Otherwise two disjoint marks occur. Discard the second edge's events,
paying at most $(1+o(1))2V^2 3.1^{2n}/(ND)$ by counting both possible
matchings. Both errors decay exponentially. Single vertex counts have
the same argument with just one possible mark.

Chebyshev and a union bound on a geometric grid from $3.1^{-n}$ to 1
of ratio $1+1/n$ give simultaneous relative error $o(1)$ for all these
counts by monotonicity. Cap weights at the upper $3.1^{-n}$ quantile.
Every nonempty superlevel of the capped function corresponds to a
rank interval of length at least $3.1^{-n}$ up to null sets. Integrating
the two level counts gives edge energy at least $(1-o(1))D/N$ times
the square of the capped mass. After normalization let f be the removed
mass. It lies on at most $(1+o(1))N3.1^{-n}$ vertices, giving diagonal
energy at least $(1-o(1))f^2 3.1^n/N$. If $f\ge1/n$ this alone suffices,
and otherwise the capped mass suffices.

## Consequence

The same pair spectrum admits misleading local subset laws and a Gaussian
realization that fails even after extensive local processing. Neither
argument bounds unrestricted codes. The missing operation is global.
The [cycle extension](CYCLE_EXTENSION.md) already handles summed triple
conditions in a different model. The global test here should retain a
single amplitude for all frequencies, with the convolution identities of
an actual indicator, without assuming closeness to either model.

# Every completion of a flat pair law needs a large centered variance

The [cycle repair](CYCLE_EXTENSION.md) passes all H-row-centered
pair squares at mass $k=T^{n-o(n)}$. This leaves a problem with
their **upper** size. We first allow arbitrary triple and quadruple
laws, retaining only the pair hypothesis below. The mixed test
uses one vertex and an entire pair sum. The pair sum may depend
on the triple law.

Keep the notation N, q, G, H, $\eta$ of that proof and the fixed-size
[model](MOMENT_LIFT.md) at degree four. Suppose the singleton moments
are uniform. Let $D_j$ denote the probability densities relative
to uniform words of the ordered distinct j-tuples, obtained by
dividing moments by $(k)_j$ and multiplying by $N^j$, with value
zero on repeats. They marginalize by the size equations. Assume
$$
 \|D_2-H\|_\infty=o(\eta^{n/2}).
$$
Then full PSD at $k=T^{n-o(n)}$ forces an H-row-centered symmetric
f supported on separated pairs, of uniform norm one, with
$$
 \frac{\mathcal E P_f^2}{k^2}
 \ \ge\ \left(\frac{3\eta T^3}{49}\right)^n e^{-o(n)} .
$$
The base exceeds 1.30 using $T>3.317$ and $\eta>.582$.
This excludes the repaired family even if its triple moments are
replaced arbitrarily while keeping the pair assumption and the
subexponential upper estimate on centered second moments.
It does not exclude all degree-four systems.

## Proof

Pin a word z. In the inner product weighted by H on pairs take
$F(x,y)=D_3(x,y,z)/H(x-y)$, extended by zero off separated pairs.
Subtract the orthogonal projection onto additive functions
$u(x)+u(y)$. The residual f, set to zero off support, satisfies
$\mathbb E_y H(x-y)f(x,y)=0$. Writing $h=1-1/q$ the normal equation is
$$
 (hI+H*)u=D_2(\cdot,z),
$$
where convolution is normalized. Its inverse is uniformly bounded
in supremum norm for large n. Indeed $H*=J-G*$ with J averaging,
$hI+J$ has bounded inverse and $\|G*\|_{\infty\to\infty}$
is at most $(\mathbb E|g|)^n=o(1)$. Substitution of
$1/2-G(\cdot-z)$ incurs error $O(q^{-1}+\eta^n)$ against the
reference H, by Cauchy–Schwarz on $G*G$. Thus
$$
 u(x)=1/2-G(x-z)+o(\eta^{n/2})
$$
uniformly.

Whenever x is confusable with z, including equality, the triple
vanishes. On that region the residual on separated pairs is
$G(y-z)+o(\eta^{n/2})$. Its uniform squared norm is at least
$(1-o(1))(3/7)^n\eta^n$. For each such x the removed y with
$x\sim y$ occupy only $(3/7)^n=o(\eta^n)$ of y and $|G|\le1$.
The uniform error is negligible in conditional $L^2$.
Normalize f to uniform norm one. By orthogonality and the fixed
lower bound for H on its support,
$$
 \mathbb E_{x,y} D_3(x,y,z) f(x,y)
 \ \ge\ \Omega((3\eta/7)^{n/2}).
$$

In $\mathcal E X_z P_f$ the distinct contribution is this last
quantity times $(k)_3/N$. The two repeated terms together are
$2(k)_2\mathbb E_y D_2(z,y) f(z,y)/N$. They might be large
for arbitrary normalized f, so we bound this particular row.
Before normalization $F(z,y)=0$ and the residual is bounded
there by a constant. More precisely the row equals
$G(y-z)+o(\eta^{n/2})$ on its support and is H-centered.
Its pairing with $D_2$ is $o(\eta^n)$ by the assumed error,
before normalization. Hence the ratio of the repeated terms
to the distinct contribution is
$o(\eta^n)/(k(3\eta/7)^n)=o(1)$ as $T>7/3$.
Finally use $\mathcal E X_z^2=k/N$ and Cauchy–Schwarz for the
degree-two moment matrix. This gives
$\mathcal E P_f^2/k^2\ge\Omega(k^3(3\eta/7)^n/N)$, as claimed.

## Check on the repaired family

The retained graph sum without Z has two-word marginal $H+O(\eta^n)$ uniformly.
The empty graph and edge 12 give H. In any other retained term
integrate out 3 and 4. An incident vertex among them of degree one
costs $1/q$. A degree at least two costs at most $\eta^n$ by
Cauchy–Schwarz, with remaining factors bounded by one. For Z use
the 12 versus 34 cut against a normalized row indicator and the
constant function. The entry bound is $N e^{o(n)}/q^2$, whose
base $7/T^2$ is below $\sqrt\eta$ but **above** $\eta$.
Thus including Z the bound is $O(\eta^n)+Ne^{o(n)}/q^2$.
Normalization preserves the required little-o estimate. This is
the only marginal control needed for the obstruction.

The pentagon does not inherit this numerical contradiction.
For its analogous g one has $\eta= (3+2(1/\varphi)^4)/5$
since the off-neighbor
entry is $-\cos(8\pi/5)/\cos(\pi/5)=-1/\varphi^2$
with $\varphi=(1+\sqrt5)/2$. The base $3\eta(\sqrt5)^3/25$
is below one. No assumptions on keyed-flat examples are required.

## A common witness independent of the completion

In fact we can choose the same f for every triple at fixed pair
data. On the H-supported domain let
$$
 b(x,y)=-\mathbf1_{\{x\sim z\text{ or }y\sim z\}}(u(x)+u(y))
$$
including equality in the confusability test. Let $\Pi$ be orthogonal
projection in the H inner product onto the H-row-centered space.
Use $\Pi b$ instead of the residual in the proof above. Indeed
$$
 \langle \Pi b,F\rangle_H=\langle b,\Pi F\rangle_H
 =\|b\|_H^2\asymp(3\eta/7)^n .
$$
The equality uses only support and marginals. The upper estimate
follows by summing over both choices of forbidden endpoint.
Also $\|\Pi b\|_2=O(\|b\|_H)$ on this domain. Its row at z has
norm $O(\eta^{n/2})$. To see this, the subtracted additive term
has coefficients $(hI+H*)^{-1}\mathbb E_y H(x-y)b(x,y)$,
uniformly $O(\eta^{n/2})$ by Cauchy–Schwarz for $x\sim z$
and boundedness times $(3/7)^n$ otherwise. Thus the same estimate
for repeated indices works directly before normalizing. The pairing
is positive so this projected witness is nonzero.

## Exact test for arbitrary pair data

For general symmetric translation-invariant $D_2$ take K to be its
integral operator under uniform measure. Work in the symmetric
pair space with measure $D_2$, ignoring null entries. Use the
row-centered subspace now defined with **this** weight.
Let $L=I+(k-1)K$. Assume $k>3$. PSD requires $L\succeq0$,
so $I+K$ is invertible. Set
$$
 (Af)(z)=\mathbb E_{x,y}D_3(x,y,z)f(x,y),
$$
and define B by its quadratic form on the centered subspace,
$$
 \langle f,Bf\rangle=2\|f\|_{D_2}^2+
 4(k-2)E_3 f_{12} f_{13}+(k-2)(k-3)E_4 f_{12} f_{34}.
$$
For nonnegative consistent tuple marginals, full PSD is equivalent
to $L\succeq0$, range of A contained in range of L, and
$$
 B\succeq(k-1)(k-2)^2 A^* L^+ A, \tag{1}
$$
where the plus denotes the Moore–Penrose inverse. The pair sum for
an additive coefficient reduces to a linear sum by exact cardinality,
and the constant is also linear modulo the size equation. Null pairs
have zero higher entries by nonnegative marginalization. Thus it
suffices to test $P_f$ plus an arbitrary linear sum with coefficients
g. The two diagonal forms are $(k)_2 B$ and $kL$. The mixed form
is $(k)_3\langle g,Af\rangle$ since the repeated terms vanish by
row centering. Completing the square proves both directions.
Under translations the right side has rank at most one per
character since each output character space is one-dimensional.

Even without specifying $D_3$ there is an explicit necessary
inequality. Form b as above using $u=(I+K)^{-1}D_2(\cdot,z)$
and project with weight $D_2$. Then $(A\Pi b)(z)=\|b\|_{D_2}^2$
by the same projection identity. The square with $X_z$ requires
$$
 \langle\Pi b,B\Pi b\rangle
 \ge (k-1)(k-2)^2\|b\|_{D_2}^4/N.
$$
This test still contains unknown moments on its left, linearly.
One can allow every pair law rather than identifying it with H.
A proof of strictness would need to exclude all allowed completions
at the target rate. The estimate for the specific repair does not.

## A stronger requirement for the repaired triple

Hold the lower layers through triples from Cycle extension fixed,
while allowing **all** nonnegative fourth completions. Any completion
passing full PSD must have exponentially enhanced joint probability
for two occurrences of the same short displacement. Let a be two
in position 2 and zero elsewhere. In normalized ordered densities,
$$
 J_a=\mathbb E_{x,y} D_4(x,x+a,y,y+a)
 \ \ge\ (T\eta^2)^n e^{-o(n)},\qquad T\eta^2>1.12 . \tag{2}
$$
So even a pointwise subexponential change to the bounded fourth
density cannot repair it with these triples. In particular the issue
is independent of the operator norm guarantee on the new fourth
layer. This statement also holds with the original product-of-six
triple marginal, as explained below.

Take $\phi(x)=\sqrt2\cos(2\pi x_1/7)$ and
$$
 P=\sum_x\phi(x)X_xX_{x+a},\qquad S=\sum_x\phi(x)X_x.
$$
We first show $\mathcal E S^2\le k e^{o(n)}$ and
$$
 \left|\mathbb E_{x,z}\phi(x)\phi(z)D_3(x,x+a,z)\right|
 \asymp\eta^n. \tag{3}
$$
For the first estimate, every nonempty graph term in the marginal
paired against $\phi_1\phi_2$ costs at most $2/q$. Fix all but
the endpoints of any one edge and apply the G convolution bound.
Z costs $e^{o(n)}/q^2$. The repeated-index term is k.

For (3) use vertices $1=x,2=x+a,3=z,4=w$. In the retained sum,
any term with edge 34 costs at most $2/q$ after fixing x. Without
34 a single incident edge at 4 integrates to $1/q$. If 4 has two
edges, then 3 has at most one (otherwise a cycle was removed).
No edge at 3 gives zero and one edge at 3 costs $O(1/q)$ since
$\phi$ is an eigenfunction. With 4 isolated the same argument
leaves exactly $H_{12}G_{13}G_{23}$. The Z contribution is at most
$O(\sqrt N)e^{o(n)}/q^2$ by testing cut 12 versus 34 against
$N\mathbf1_{2=1+a}\phi_1$ and $\phi_3$. Both error bases are below
$\eta$. The main term equals
$$
 (1-g(2))\,\mathbb E_t[g(t)^2\cos(2\pi t/7)]\,
 \mathbb E_t[g(t)g(t+2)]\,\eta^{n-2}.
$$
The two expectations lie respectively in $(.27,.28)$ and
$(-.034,-.032)$ by substitution of the cubic bracket from the
certificate. Normalization tends to one. For the original product,
the excluded case with both 3 and 4 of degree two and no 34
contributes $O(\eta^{2n})$ by Cauchy–Schwarz separately at both.
This proves (3) for both choices.

The ordered distinct contribution to $\mathcal E PS$ has size
$\asymp k^3\eta^n/N$. Repeated terms cost $O(k^2/N)$ by bounded
pair density, negligible as $T\eta>1$. In $\mathcal E P^2$,
identical pairs cost $O(k^2/N)$ and three distinct words cost
$O(k^3/N^2)$ by bounded triple density. Four distinct words cost
at most $2k^4 J_a/N^2$ by nonnegativity. Thus Cauchy–Schwarz gives
$$
 J_a+O(N/k^2+1/k)\ \ge\ k\eta^{2n}e^{-o(n)} .
$$
This proves (2). On the pentagon the analogous numerical base
$\sqrt5\,\eta^2$ is below one. For a general completion other
triples may avoid (3). This is the assumption to test before
using the required peak as an unrestricted obstruction.

## What one spherical degree recovers

Bucket 96 concerns predicting a lower mode from partial phase information.
Here we observe the entire degree on an equatorial heptagon exactly.
This distinction matters for the mixed test.

Put $p_j=(\cos(2\pi j/7),\sin(2\pi j/7),0)$.
The restrictions of degree $l$ spherical harmonics span the characters
of orders $-l,-l+2,\ldots,l$ on this ring. Indeed a homogeneous polynomial
on the equator is a sum of monomials in $x+iy,x-iy$ of total degree $l$.
Every such polynomial P has a homogeneous harmonic extension
$$
 \sum_{a=0}^{\lfloor l/2\rfloor}
 \frac{(-1)^a z^{2a}}{(2a)!}\Delta_{xy}^a P
$$
by cancellation under the three-dimensional Laplacian.
The step two is invertible modulo seven, so the rank is
$\min(l+1,7)$. Degree seven contains every frequency, with orders
$7,-7$ duplicating the constant. Degree six already suffices.
Thus all lower-degree linear measurements of ring weights follow from
either complete degree. For complementary weights the nonconstant
coefficients simply reverse sign. The proof applies to any odd ring
with seven replaced by its size.

In the mixed test the seven Fourier coefficients of a pair statistic
at a fixed displacement on one site can therefore be read in either
basis. Invertible changes of basis preserve positivity by congruence.
Recovering all single-site marginals still loses correlations. For
example the separated codes $\{00,22\}$ and $\{02,20\}$ have identical
single-site data. Their joint character of order $(1,-1)$ averages
to 1 and $\cos(4\pi/7)$ respectively. Full tensor measurements recover
the joint law but the channel does not provide those measurements.

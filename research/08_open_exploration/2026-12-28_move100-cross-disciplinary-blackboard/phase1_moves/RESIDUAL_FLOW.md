# From signed currents to simultaneous demands

[G268](../G268.md) fixes two particular seeds. We now allow any
separated code on n sites and derive a bound on each individual
assignment in a common fractional matching. The [phase formula](CLIFFORD_PHASE.md)
then uses a fixed representation independent of any seed.

Put $T=7/(1+2u)$ with $u=1/(2\cos(\pi/7))$. The one-site Gram
matrix $I+uA$ is PSD by the cycle eigenvalues. Its tensor power K
gives unit vectors $v_x$ and a handle h with squared norm $T^n$
and $\langle v_x,h\rangle=1$ (take the sum of the vectors divided
by the common row sum). On a separated code the vectors are orthonormal.

## An adaptive choice

At a block of d sites choose any separated anchor W. Split its
local handle into the vectors indexed by W and the residual
$h_d-\sum_{w\in W}v_w$. They are orthogonal, of weights one and
$T^d-|W|$ respectively, using squared norms. Recurse on unused
sites, letting the next block and anchor depend on the preceding
choices of summands. Each leaf gives a tensor $h_y$. These sum to
h and are orthogonal at the first split where the paths differ.
The overlap with a physical input is a product of the ordinary
entries $K_d(x,w)$ and residual entries $1-\sum_w K_d(x,w)$.

More generally take any real orthogonal splitting of h, discarding
zero pieces. Write $w_y=\|h_y\|^2$, $a_{xy}=\langle v_x,h_y\rangle$.
Every separated code can send one unit from each x to these leaves,
with column capacities $w_y$ and individual capacities
$2\max(0,a_{xy})$. Indeed for any subset S of messages and B of
leaves, put $v_S=\sum_{x\in S}v_x$ and $h_B=\sum_{y\in B}h_y$.
Then
$$
 |S|=w(B)-\|v_S-h_B\|^2+2\sum_{x\in S,y\notin B}a_{xy}.
$$
This gives every required cut inequality. Max-flow min-cut proves
the claim. Negative overlaps cannot be used, even when nonzero.

## Retaining the signs in powers

For a law p on a separated code define
$$
 L(p)=\max_{|z_y|=1}\sum_x p_x\log|\sum_y a_{xy}z_y|.
$$
Ignore zero probabilities. The all-ones choice gives zero.
There exists one joint law q with first marginal p satisfying
$$
 D(q_Y\Vert w/T^n)\le n\log T-H(p)-2L(p),\qquad
 \sum_{xy}q_{xy}\log\frac{q(y|x)}{|a_{xy}|}\le-L(p).
$$
The second expression need not be nonnegative.

First let p be rational. For admissible r the polynomial
$\prod_x(\sum_y a_{xy}z_y)^{rp_x}$ has torus maximum $e^{rL(p)}$
and only polynomially many monomials for fixed n. Some coefficient
at output type b has magnitude at least $e^{rL(p)-o(r)}$.
For every input string of type p it equals the overlap of the
product input vector with the sum of all handle tensors of type b.
Bessel gives
$$
 |\mathrm{Type}(p)|\,|\mathrm{coefficient}|^2
 \le |\mathrm{Type}(b)|\prod_y w_y^{rb_y}.
$$
In the expansion for one input string some joint type with margins
p,b has absolute contribution at least the coefficient magnitude
divided by polynomially many types. Its multiplicity is at most
$\exp(rH_q(Y|X))$. Taking a common convergent subsequence proves
both bounds by multinomial counting. Approximate a general p on its
positive support. L is lower semicontinuous there by testing any
fixed phases giving finite objective. Compactness gives the claim.

## Review

Both indexes were checked for residual anchors, weighted Hall tests,
adaptive Bessel, signed cuts, entropy and polynomial phase cancellations.
The synthesis specialist proposed the adaptive anchor, checked the
capacitated cut proof and supplied the coefficient strengthening.
The converse specialist found an adaptive bipartite coloring test on
the 707 alphabet. [Hidden guards](HIDDEN_GUARDS.md) already shows
why isolated first-separation prices may hide extensive losses.

Gemini first recovered the [existing entropy argument](../../../../docs/RESEARCH_BOARD.md#s1-entropy-proof-obligation).
Its subsequent support Hessian test excludes six occupied points on
a line above u by the path eigenvector, but every separated support
passes the PSD condition. On [G269](../G269.md), the construction
specialist independently derived the degree and clock checks.
Gemini stressed the distinction between a half loss and a rate loss
and suggested controlling the actual label pair types. The conditional
type test quantifies the needed suppression. No new benchmark follows
from that sufficient condition alone.

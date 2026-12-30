# A code determined by 969 directions

[Pair descent](PAIR_DESCENT.md) showed that complete pair counts
of a product of 367-word seeds force a product, leaving every
individual phase inventory open. [Gluing tests](GLUING_TESTS.md)
resolved a prescribed two-source inventory. Here we allow **all**
phase choices and need no measurements mixing separate blocks.

Let C be the [367-word seed](../../../../external/c7_proof_bundle/certificates/witness_k5_367.json)
centered by subtracting $(2,4,2,2,0)$ modulo seven. A line power
measurement in direction v means the cyclic autocorrelation of
the seven counts of $v\cdot x$. Equivalently take the power
$|\sum_x\zeta^{v\cdot x}|^2$ as an exact algebraic number together
with the mass. Its conjugates give all nonconstant Fourier powers
of the histogram. Here $\zeta=\exp(2\pi i/7)$.

**Theorem.** Take a set S of size $367^k$ on $5k$ sites. On each of
k disjoint five-site blocks assume just the 969 line autocorrelations
specified below agree with those of C scaled by $367^{2(k-1)}$.
Then S is exactly a product of independently translated copies of
C or $-C$. Conversely all these choices work. No separation hypothesis
is needed. In particular these are all realizations with the full
difference counts of the repeated seed.

More generally let $|S|=367m$ where every prime factor of m is
3, 5 or 6 modulo seven. S may have additional coordinates. On any
five-site block with the stated measurements scaled by $m^2$,
the projection is **exactly uniform** on a translate of C or
$-C$, each of its 367 words occurring m times. For a separated
S with q disjoint such blocks one obtains
$$
 |S|\le 367^q \alpha(C_7^{\boxtimes(n-5q)}).
$$
Indeed fix the q projected words and use separation in the remaining
sites. For the first assertion the upper bound on support size is
attained, forcing the whole product.

## How the histogram signs are synchronized

Take representatives v with first nonzero entry one. For
$h_j=|\{x\in C:v\cdot x=j\}|$ set
$$
 A=\sum h_j\zeta^j,\qquad F_C(v)=\sum_j j^3h_j\pmod7.
$$
Select the v for which the absolute field norm of A is a rational
prime and $F_C(v)\ne0$. The [integer checker](../checks/prime_lines.py)
finds 969 out of 2801 and rank 210 on all homogeneous degree-six
monomials in five variables over $\mathbb F_7$.

For the norm calculation set $x=\zeta+\zeta^{-1}$, so
$x^3+x^2-2x-1=0$. With $g,b,c,d$ the autocorrelations at
$0,1,2,3$, the squared amplitude is
$(g-d)+(b-d)x+(c-d)(x^2-2)$. The determinant of multiplication by
this element on $1,x,x^2$ is the norm of A in the full field.
The checker uses exact trial division.

Let f be the projected counts of S divided by m. They may be
fractional. But on each selected direction the actual histogram's
autocorrelation is divisible by $m^2$. By [Pair descent](PAIR_DESCENT.md)
the histogram itself is divisible by m, so f has **integer** line
counts there. Center f by a translation over $\mathbb F_7$ using
its first moment. All denominators and the mass 367 are invertible
modulo seven. This does not affect any power.

A centered integer histogram of that mass and power must be h or
its reflection. Indeed $(A)$ has prime index in $\mathbb Z[\zeta]$
by the integral multiplication determinant, hence the quotient is a
field. For an alternate amplitude B, $B\bar B=A\bar A$ implies
$A\mid B$ or $A\mid\bar B$. The quotient has modulus one at every
embedding. The seven-point Parseval argument in [Phase trace](PHASE_TRACE.md#reducing-the-phase-choice-to-ideals)
gives a signed seventh root of unity. Equal masses exclude the
minus sign modulo $\zeta-1$, and centering removes the shift.
This proof needs no unique factorization assumption.

Now $F_f(v)=\sum_x f(x)(v\cdot x)^3$ is a homogeneous cubic modulo
seven. The sextic $F_f^2-F_C^2$ vanishes on the selected lines.
The verified rank gives a polynomial identity. Consequently one
global sign works, since the polynomial ring is an integral domain.
All selected cubic values are nonzero. Reflecting f if necessary,
its histograms agree exactly with those of C on every selected line.

## Extending to a nonnegative marginal

For the selected directions V form
$$
 K(z)=\sum_{v\in V}(7[ v\cdot z=0]-1).
$$
Take T to contain C and the four extra points
$(1,4,5,6,2),(2,4,4,3,3),(5,2,3,0,1),(6,2,2,4,2)$.
Write $H_{ij}=K(T_i-T_j)$. There are weights u on T such that
$$
 P(x)=\sum_{t\in T}u_tK(x-t)
 \quad\text{is one on C and strictly below }19/20\text{ off C}.
$$
Consequently $\sum fP=\sum_{x\in C}P(x)=367$ by equality of
the selected histograms. Positivity forces support in C. Furthermore
$H$ is invertible, so f equals $1_C$. Indeed pad the difference with
zeros on the four extra points. Convolution with K vanishes everywhere
by the line equalities, in particular on T.

Here is the integer certificate for the exact extension. All matrix
norms below are maximum absolute row sums. Set $s=10^{11}$ and b
equal to one on C, $2/5$ on the extras. The checker constructs
an integer matrix B and vector w by rounded residual corrections.
It verifies
$$
 \|sI-HB\|_\infty=1789234=\rho,\quad
 \|B\|_\infty=85774991=\beta,\quad
 \|sb-Hw\|_\infty=10952=e.
$$
Thus $H$ is invertible and $\|H^{-1}\|_\infty\le\beta/(s-\rho)$
by the geometric series. Choose $u=H^{-1}b$. Then
$\|su-w\|_\infty\le\beta e/(s-\rho)$.
The largest off-code value for w is 94404072512 and
$\max |K|=5814$. The corrected maximum for u is bounded by
$$
 (94404072512+371\cdot5814\cdot\beta e/(s-\rho))/s<19/20.
$$
All comparisons including the final inequality use integers.
A strict gap between the minimum on C and maximum outside C would
suffice for a set of 367 points. Exact equality on C is needed here
because a projected distribution could concentrate on a subset.

## Scope and stability

Once histograms are oriented the last step has a metric version.
For any probability law p and uniform law q on C, writing $p_v,q_v$
for their line probabilities gives
$$
 p(C^c)\le 140\|u\|_1\sum_{v\in V}\|p_v-q_v\|_\infty
$$
by expanding $20|\sum_x(q-p)P|$. For disjoint blocks with off-code
probabilities $\epsilon_i$, a uniform set on $5k$ sites has
$$
 \log |S|\le\sum_i\big[h_2(\epsilon_i)+(1-\epsilon_i)\log367+
                  \epsilon_i\log(7^5-367)\big]
$$
by entropy subadditivity, using the same log base for binary entropy.
This also works with separately chosen translations and reflections.
Thus average error tending to zero caps the limiting rate at
$367^{1/5}$. The metric hypothesis is on oriented histograms.
No robustness of prime norms under real perturbations is inferred.

The step using sextics cannot simply be imposed on the whole product.
Reflecting just one factor changes the global cubic from a sum to
a difference and preserves every power. With both masses prime to
seven and both cubics nonzero their squares differ as polynomials.
Every direction forcing a cubic square then lies on a nonzero
sextic. We avoid this by descending to individual blocks.

This seed has rate $367^{1/5}=3.257865966\ldots$, below the
unrestricted lower bound. Its classification gives no bound on
codes with unrelated spectra. See [local reconstruction](LOCAL_PHASES.md)
for a criterion independent of the seed and [G260](../G260.md)
for reviews.

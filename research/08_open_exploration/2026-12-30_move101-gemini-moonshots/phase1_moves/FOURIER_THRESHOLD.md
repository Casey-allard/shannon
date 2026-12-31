# Exact convergence thresholds on one infinite source

Use [admissible processes](SINGULAR_OUTPUT.md), with separation at
a deterministic unbounded sequence of prefix lengths. Write
$\Theta=\Theta(C_7)$. The [finite output tradeoff](PREFIX_NOISE.md#exact-asymptotic-tradeoff-for-a-memoryless-channel)
is insensitive to subexponential divergence. Consistency across
lengths imposes an additional condition on rare events.

## Rare outputs at the threshold

Let $r>1$, $S_r=7e^{-H_r(q)}$ for iid additive noise q nonuniform
on its support, and $L_n$ the noisy output density relative to
uniform. If $\Theta\le S_r$, then for every admissible process
$\sup_n\|L_n\|_r=\infty$.

Indeed if these norms were bounded, the martingale would converge
in $L^r$, so $L_n^r$ would be uniformly integrable. Define
$w(z)=q(z)^r/\sum q^r$. Then $H(w)<H_r(q)$, since
$D(w\Vert q)=(r-1)(H_r(q)-H(w))/r>0$.
A typical set F for $w^{\otimes n}$ of mass tending to one has
size at most $\exp(n(H(w)+\epsilon))$ for any fixed positive
$\epsilon$ (use the law of large numbers for self-information).
At a separated length, let C be the support of size M at most
$S_r^n$. For sufficiently small $\epsilon$, $C+F$ has exponentially
small uniform measure. Yet summing just the individual input
contributions to the rth power gives
$$
 \int_{C+F} L_n^r\,dU
 \ge 7^{n(r-1)}\sum_x p_x^r\sum_{z\in F} q^{\otimes n}(z)^r
 \ge (S_r^n/M)^{r-1} w^{\otimes n}(F).
$$
Here p is the input law and powers of sums dominate sums of powers.
This contradicts uniform integrability. For $1<r\le2$ the
[one-source construction](SINGULAR_OUTPUT.md#one-deterministic-source-for-the-entire-family-of-noise-laws)
proves the converse simultaneously above all these thresholds.

## A power series of the input alone

For a finitely supported frequency k on the positive integers put
$$
 f(k)=\mathbb E\exp(2\pi i\langle k,X\rangle/7),\qquad
 A_X(z)=\sum_k z^{|\operatorname{supp}k|}|f(k)|^2.
$$
For $0<z<1$ this is the increasing limit of squared output norms
for $q=\sqrt z\,\delta_0+(1-\sqrt z)U_1$ by finite Parseval.
Here $S_2=7\sum q^2=1+6z$. Consequently
$$
 \boxed{\quad\exists\,X\ \text{admissible with }A_X(z)<\infty
 \quad\Longleftrightarrow\quad 1+6z<\Theta.\quad}
$$
One process works for the whole open interval. The maximum radius
of convergence is $(\Theta-1)/6$ and every admissible series
diverges at this endpoint. If a coefficient is infinite take the
radius to be zero. The existence assertion does not assume
stationarity or a fixed depth of memory.

## The two surviving heptagon harmonics

For the Lovász matrix $P=I+uA_{C_7}$ and $s=1+2u$, let
$\lambda_j=(1+2u\cos(2\pi j/7))/s$. Thus $\lambda_0=1$,
$\lambda_{\pm3}=0$ and $\lambda_{\pm1},\lambda_{\pm2}>0$.
Define
$$
 B_X(z)=\sum_k z^{|\operatorname{supp}k|}
           |f(k)|^2\prod_{i\in\operatorname{supp}k}\lambda_{k_i}.
$$
For **every** $0<z<1$,
$$
 \boxed{\quad \exists\,X\ \text{admissible with } B_X(z)<\infty
 \quad\Longleftrightarrow\quad 1+z(T-1)<\Theta.\quad}
$$
The proof cannot assume that the walk has a nonnegative
convolution square root. Such a root would have its support
inside a clique, giving autocorrelation at zero at least $1/2$,
whereas $1/s<1/2$.

For necessity take an infinite iid Bernoulli mask of density z.
At length n retain the coordinates in the mask, say S, and set
$$
 H_n(S)=\mathbb E_{X,X'}\prod_{i\in S} TP(X_i,X'_i)
$$
with independent inputs. For a fixed mask this is nondecreasing
in n by expansion in nonnegative Fourier weights, using only
frequencies supported in S. Its mask expectation tends to
$B_X(z)$. If finite, the sequence is dominated by an integrable
limit. At each separated length $H_n(S)\ge T^{|S|}/M$ by entrywise
nonnegativity and the diagonal. Put $D=1+z(T-1)$. Weighting mask
probabilities by $T^{|S|}/D^n$ changes the inclusion probability
to $zT/D>z$. On the event that the empirical fraction exceeds
the midpoint of the two probabilities, the original probability
tends to zero while the tilted one tends to one. If $\Theta\le D$,
the expected contribution there is at least $(D^n/M)(1-o(1))$,
contradicting domination. At $z=1$ there is no change of mask law,
so the proof makes no endpoint assertion there.

For sufficiency one can impose the following additional tests
in the [deterministic construction](SINGULAR_OUTPUT.md#one-deterministic-source-for-the-entire-family-of-noise-laws).
At stage j take each frequency type F of length N and its subset
$F^+$ of frequencies nonzero somewhere in the new block.
For fresh shifts each such Fourier coefficient is an average
over M parents of independent mean-zero terms of modulus at
most one. Thus the expected sum of their squares is at most
$|F^+|/M$. Add these sums divided by their bounds for nonempty
$F^+$ to the previous selection criterion. The joint budget
is at most $2b_N$, affecting the old bounds only by a constant.
All comparisons are finite (the additional values are real
algebraic). For any nonnegative weights $w_0=1,w_1,\ldots,w_6$
with sum D, the new increment of the weighted series is at most
$$
 \frac{2b_N}{M}\sum_{k\in\mathbb Z_7^N}\prod_i w_{k_i}
 =\frac{2b_N}{M}D^N.
$$
It is summable when $D<\Theta$. Taking $w_j=z\lambda_j$ for
nonzero j proves the claim since $\sum_j\lambda_j=T$.
This argument selects **one** process simultaneously for all
the weights, without any assertion of independence of its
Fourier coefficients.

## The missing implication

Equality with theta is equivalent to one admissible process for
which the two-harmonic series converges for every $z<1$ in the
positive interval. A proof of divergence for every admissible X
at any one fixed $z<1$ gives the strict ceiling $1+z(T-1)$.
The diagonal obstruction above assumes the ceiling it tests.
The construction uses actual separated blocks of unknown optimum
rate. Neither direction alone determines the threshold.

## What changes at the unmasked endpoint

At $z=1$ the condition is stronger in form. Exactly
$$
 \exists\,X\ \text{admissible with }B_X(1)<\infty
 \quad\Longleftrightarrow\quad
 \limsup_{n\to\infty}\alpha_n/T^n=1 .
$$
Indeed at separated lengths n the partial sum is
$B_n=T^n\sum_x p_n(x)^2$ since all off-diagonal entries of the
product walk vanish on the support. For separated lengths $m<n$
the suffix at each m-prefix is separated, hence
$B_n\ge B_m T^{n-m}/\alpha_{n-m}$ by Cauchy–Schwarz.
If bounded, the increasing partial sums converge to a positive
limit. Choose pairs of late separated lengths with differences
tending to infinity. The ratios tend to one, proving necessity.
Conversely take independent uniform maximum blocks at lengths
with $\alpha_n/T^n\ge1-2^{-j}$ for block number j starting at one.
The partial sums at the block ends are bounded by the convergent
product of the inverse factors. This proves sufficiency.
An asymptotic root equal to T does not by itself supply these
relative errors. An obstruction at this single endpoint would
still need a transfer to some $z<1$.

## A finite target with no consistency requirement

For fixed $0<z<1$ let $K_z=(1-z){\bf1}{\bf1}^\top+zTP$ and
$D=1+z(T-1)$. Define
$$
 \beta_n(z)=\min_{p\ {\rm on\ a\ separated\ support}}
 p^\top K_z^{\otimes n}p.
$$
For every positive n, $\beta_n(z)>1$. In fact Fourier expansion
gives
$$
 \beta_n(z)\ge1+z^n(T^n/\alpha_n-1).
$$
Every nonconstant term in the unmasked energy retains at least
a factor $z^n$. Also $T^n$ cannot be an integer, since the
cyclotomic automorphism taking $e^{i\pi/7}$ to its cube replaces
$\cos(\pi/7)$ by $\cos(3\pi/7)$ and gives a strictly smaller
positive conjugate. This finite inequality alone gives no divergence.

* If $\Theta>D$, then $\sup_n\beta_n(z)<\infty$. Take a fixed
  base of length d and rate $R>D$. For depth m trees the expected
  energy of the uniform law is at most
  $D^d\sum_{j=0}^m(D/R)^{jd}$. Indeed pairs with j shared
  blocks have fraction at most $R^{-jd}$, shared factor $D^{jd}$,
  next factor at most $D^d$ and all later factors average to one.
  This also covers identical pairs. Pad any remaining fewer than d
  letters by a single word at cost at most $D^d$. This padding
  step matters because arbitrary intermediate prefixes of the
  infinite source need not be separated.
* If $\Theta<D$, the diagonal gives $\beta_n(z)\ge(D/\Theta)^n$.
  At equality the infinite-source divergence does not imply
  divergence of finite optima with unrelated input laws.

Thus for **each** fixed z, unboundedness even along a subsequence
implies $\Theta\le D$, and boundedness implies $\Theta\ge D$.
In particular
$$
 \Theta=T\quad\Longleftrightarrow\quad
 \forall z\in(0,1)\quad\sup_n\beta_n(z)<\infty .
$$
No uniform bound as z increases to one is required. A direct
test of divergence needs actual separated supports. With
$b=1-z+zTu$, a distinct pair having i coordinates at distance
one and j coordinates at distance two or three weighs
$D^{n-i-j} b^i (1-z)^j$. If a candidate sequence has bounded
diagonal cost, the remaining task is to force unbounded summed
mass from those pairs. Counting just the forbidden pairs cannot
supply this.

[Small controls](../checks/fourier_threshold.py) compare mask and
Fourier sums on a heptagon line and the nonlinear pentagon example,
and check all noise types in a two-level experiment. On the
pentagon example the masked energy stays one as required. No
complement or rank estimate is used. The independent-translation
construction relies on transitive symmetries preserving separation.

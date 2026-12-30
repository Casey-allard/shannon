# A common phase formula for the unrestricted gap

Let $A_n$ be the maximum code size and $T=\vartheta(C_7)$.
We construct a test on arbitrary positive arrays, with no given code
or prescribed alphabet of blocks. It gives a factor 16 approximation
to $T^n/A_n$ at **every n** and an exact limit for capacity. It
does not yet evaluate the limit. The array and sign spaces are
exponential in n.

## One fixed bounded representation

Use the real Clifford algebra on four anticommuting generators
$e_j^2=-1$, with the 16 ordered monomials orthonormal. Only signed
permutations of the monomial basis are needed. For background see
[Colombo, Kraußhar and Sabadini on paravectors](https://re.public.polimi.it/bitstream/11311/1158971/2/11311-1158971_Colombo.pdf#page=4).

Set $K=(I+uA)^{\otimes n}$, $u=1/(2\cos(\pi/7))$, A cycle adjacency.
The one-letter Gram matrix has rank five, since its eigenvalues
$1+2u\cos(2\pi j/7)$ vanish just at $j=\pm3$. Take unit vectors
in five real coordinates with this Gram matrix and first coordinate
$1/\sqrt T$ from the constant eigenvector, $T=7/(1+2u)$.

For a word x use four independent fair signs per site, shared
across **all** words. Replace a local vector v by
$v_0+\sum_{j=1}^4 \sigma_j v_j e_j$. Multiply the n factors in
site order and sum all 16 resulting coefficients to get $f_x(\sigma)$.
Then
$$
 |f_x|\le4,\qquad \mathbb E f_x=T^{-n/2},\qquad
 \mathbb E f_x f_y=K_{xy}.
$$
Indeed left multiplication by each generator is skew orthogonal.
Anticommutation makes each unit paravector act orthogonally, so
Cauchy gives the first inequality. Each choice of scalar or generator
in each factor produces one signed monomial and a distinct Walsh
character. Only the all-scalar choice survives averaging. Equal choices
in both expansions have identical monomial signs, giving the product
of local dot products. Thus the uniform bound costs a single factor
four at any length. Tensoring separately bounded scalar features
would generally pay their bounds at every site.

## The simultaneous test

Let C be the closed confusability matrix and $B=K\circ K$ the
entrywise square. For any strictly positive array q on all words put
$r_x=q_x/(Cq)_x$. For a sign function z on the $16^n$ outcomes put
$$
 R_z(x)=T^n|\mathbb E_\sigma f_x(\sigma)z(\sigma)|^2.
$$
Define
$$
 D_n=\inf_{q>0}\ \max_{\nu}\ \min_x
 \frac{\mathbb E_{z\sim\nu} R_z(x)}{(Br)_x}.
$$
The law of signs may answer q but must serve every x at once.
Then
$$
 \frac{T^n}{16A_n}\le D_n\le\frac{T^n}{A_n},
 \qquad
 \boxed{\Theta(C_7)=T\lim_{n\to\infty}D_n^{-1/n}}.
$$

**Lower estimate and extraction.** Start independent exponential
clocks of rates q and keep words earliest in their closed neighborhoods.
They separate, with inclusion probabilities r, so $Z=\sum r_x\le A_n$.
Also $Br\le1$ by averaging Bessel on the selected family tested against
each $f_x$. Choose y with probability $r_y/Z$. Round each value of
$f_y/4$ to a random sign of that mean. Conditional Jensen gives
$$
 \mathbb E R_z(x)\ge T^n\sum_y\frac{r_y}{Z}
          |\mathbb E f_x f_y/4|^2=\frac{T^n}{16Z}(Br)_x.
$$
Thus an array whose best simultaneous ratio is at most d gives a
clock construction of expected size at least $T^n/(16d)$.

**Upper estimate.** Approach the indicator of a maximum code by
positive q. On the code r tends to one, hence so does Br by the
diagonal and the preceding upper bound. For every z, Bessel on
the code gives $\sum_{x\text{ in code}} R_z(x)\le T^n$.
Average over any law and bound the minimum by the ratio of sums.
Taking roots proves the formula by supermultiplicativity of $A_n$.

One can replace z by unit vectors indexed by outcomes, squaring
the norm of the correlation. The same proof works by summing Bessel
over components. For fixed q this is a semidefinite program in the
Gram matrix of those vectors with diagonal one. The outer infimum
remains. Even a ratio bound at one length does not assert that it
persists under arbitrary correlated q in larger powers.

## One common phase and a smaller penalty

For any probability law p on all words let
$2L(p)=\max_{|z|=1}\sum p_x\log R_z(x)$, now permitting complex
phases. This is the [residual polynomial](RESIDUAL_FLOW.md) in
the function space with constant handle $T^{n/2}$ split by outcome.
Write
$$
 F_n=\inf_p\left(2L(p)+\sum_{p_x>0}p_x\log\frac{(Cp)_x}{(Bp)_x}\right).
$$
Both terms are nonnegative by the constant phase and $B\le C$.
With Euler's constant $\gamma$,
$$
 n\log T-\log A_n-\gamma-\log(16(1+n\log16))
 \le F_n\le n\log T-\log A_n .
$$
Indeed take independent standard complex Gaussians $g_y$ with
mean squared modulus one. Set $U=\sum_y\sqrt{p_y}g_y f_y$.
At every sign outcome its variance is at most 16. A union bound
on the exponential tails of squared moduli and integration give
$\mathbb E\|U\|_\infty^2\le16(1+n\log16)$. The correlation
$\mathbb E_\sigma f_x U$ has variance $(Bp)_x$, so its expected
log squared modulus is $\log(Bp)_x-\gamma$. Use
$z=U/\|U\|_\infty$ and Jensen for the normalization. The polydisc
suffices since a weighted sum of logs of moduli of linear forms
is subharmonic in each variable and can be maximized on the circles.
Adding the penalty leaves $\sum p_x\log(Cp)_x\ge-\log A_n$
by Jensen and the clocks on the positive support. For the reverse
use uniform p on a largest code, where $Cp=Bp=p$ on the support,
and apply Bessel and Jensen.

Consequently equality with theta is equivalent to existence along
unbounded lengths of laws with **both** terms sublinear. This keeps
the actual neighborhood penalty even for laws having large support.
The earlier [three energies](THREE_ENERGIES.md) uses two other
kernels and a moment parameter. Here the extra test optimizes a
single shared phase and the penalty is a mean of local log ratios.

## What is missing

The basic response from independent rounding already suffices when
Z is small. Seeking a strict upper bound requires a uniform exponential
gain for the hardest arrays, including arrays concentrated near codes.
A large response for a selected q alone does not imply one. In the
opposite direction a sequence of arrays with subexponential optimal
ratio would prove equality by the extraction above. No such arrays
or uniform gain are proved here.

Both indexes were checked for flat representations, Clifford products,
unimodular tests, Gaussian interpolation, phase mixtures and weighted
Gram demands. The synthesis specialist checked the Walsh expansion and
suggested the all-q response order. The converse specialist checked
the Gaussian estimate. Gemini independently checked the mixed-sign
argument and emphasized the near-code obstruction. The general
calibration suite passed. [Finite controls](../checks/clifford_phase.py)
test the sign implementation. The bounds above are analytic.

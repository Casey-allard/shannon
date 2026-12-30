# Large cancellations between two cliques

[Displacement](DISPLACEMENT.md) counts frequencies of a Schur
residual. That count permits a small number of global directions
per frequency. Here we localize the residual to pairs whose first
words lie in two specific cliques. Unlike bucket 70 the statistic
uses the signs of four-word contractions on a joint empirical
distribution. No assumption is made on the rank, frequency support
or form of the completion.

Keep either of the two specified triple laws and the mass
$k=\lfloor q\exp(-n^{2/3})\rfloor$. Use the cycle repair averaged
over translations and coordinates. Assume a nonnegative PSD
completion with the usual size, support and repeat equations.
Use uniform measures. As in Displacement let S be the Gram of
ordered pair indicators projected perpendicular to the singles,
scaled so its form on f is $k^{-5}\|(I-\Pi)P_f\|^2$. Thus its
**kernel** has scaling $N^4/k^5$.

Reserve two sites and use there the four tags 00, 02, 20, 22
respectively on x,y,u,v. On all other sites x and u independently
range over the binary cube $\{0,1\}^{n-2}$ and y,v are unrestricted.
Let M be the raw rectangular matrix of S on rows xy and columns uv.
All entries refer to separated distinct four-sets. The following
bounds are invariant under moving the reserved sites and applying
a common graph symmetry. Write $M_+,M_-$ for the **entrywise**
positive and negative parts.

$$
 \|M\|_{\rm op}\le e^{o(n)}1.342^n,\qquad
 \min(\|M_+\|_{\rm op},\|M_-\|_{\rm op})\gtrsim 1.35^n.
$$

Consequently the rectangle has rank at least
$(1.35/1.342)^{2n}e^{-o(n)}$. Indeed its Frobenius norm dominates
the positive-part operator norm. This is a local rank demand even
after removing every contribution explained by singles.

## Upper bound

Before projecting away singles, center each row by replacing
$X_xX_y$ by $X_x(X_y-m_x(y))$ with $m_x(y)=E[X_y\mid X_x=1]$.
The projection is unchanged. Within either family different x rows
are orthogonal by support. Their squared tests summed over x are
$O(k^2)\|f\|_2^2$ by the repeated-term estimates in
[Displacement](DISPLACEMENT.md#upper-bound-from-repeated-terms)
and [the clipped case](DISPLACEMENT.md#two-estimates-on-the-lower-moments).
For clarity in the cycle case one can average the fixed-x triple
form on $f(x,y)f(x,v)$ with arbitrary rows, first centering by H.
The proof in [Cycle extension](CYCLE_EXTENSION.md#all-centered-pair-squares)
for that term never requires symmetry of f. Conditional centering
minimizes each row second moment by fixed size. Both centerings
cost bounded norm since the allowed densities are bounded above
and below. Projecting is contractive. Cauchy–Schwarz between the
families now gives raw norm $O(N^2/k^3)$, as asserted since
$49/T^3<1.342$. The same upper bound works with arbitrary tags
provided the two first-word families are each cliques.

## A tilted distribution

On an unreserved site index a by $(x,y)\in\{0,1\}\times\mathbb Z_7$
in lexicographic order and b by $(u,v)$ similarly. Define
$$
 Y_a(z)=g(x-z)g(y-z),\quad F_{ab}=E_z Y_a(z)Y_b(z),\quad
 p=39/25,\quad
 J_{ab}=w_aw_b |F_{ab}|^p/Z,
$$
where w is the Euclidean normalization of
$(51,38,13,11,10,12,20,38,51,20,12,10,11,13)$ and Z normalizes J.
Take independent draws on all free sites. The [checker](../checks/clique_sign.py)
verifies $Z>.706$ and
$$
 .306<\exp E_J\log|F|<.313,\qquad .706/.313^{p-1}>1.35.
$$
Both signs have positive probability, so the product sign is
negative with probability tending to one half. The two tag factors
in the full star $\mathcal F=E_z G_{xz}G_{yz}G_{uz}G_{vz}$
are both $E_i g(i)^2g(i-2)^2>0$. Here $G_{xz}=G(x-z)$.
With probability tending to one, the absolute free product lies
between $.306^{n-2}$ and $.313^{n-2}$.

We prove below that on a set of J-product probability tending to one
$$
 M_{xy,uv}\ge -c_n H_{xy}H_{uv}\mathcal F-o(.306^n)
 \quad\text{with } c_n\to1. \tag{1}
$$
Use the unit row and column vectors $w^{\otimes(n-2)}$. On the
negative product sign, H is bounded below on tags and (1) gives
a positive contribution at least a constant times $|\mathcal F|$.
Testing the positive part against those vectors gives at least
$$
 \Omega(1)Z^{n-2}(.313^{n-2})^{1-p}
$$
by change of measure. The same test on M is exponentially smaller
in absolute value by the upper bound. Hence the negative part must
contribute the same exponential order.

## Pair spectrum and triple slices

Let D denote normalized distinct densities through triples and
let $m=1+O(.31^n)$ be the original four-word normalizer. The
estimates needed for both models are
$$
 \|D_2-H/m\|_2=O(.35^n),\qquad
 \|D_2-H/m\|_{\rm op,\perp 1}=O(.18^n). \tag{2}
$$
The first norm uses both arguments and, by translation invariance,
also holds in a single argument with the other fixed. To see (2)
first expand the unnormalized product of six H factors, or its
retained cycle terms, integrating words 3 and 4.

* Terms confined to 12 sum to H. Without 34, integrate each
  other vertex separately. A single incident edge gives $1/q$,
  a double gives $h^{\otimes n}(x-y)$ with $h=g*g$ and
  $\|h\|_2<.223$. A single double factor has operator norm
  $q^{-2}$, or at most $.105^n$ with edge 12 by the absolute
  mean bound for gh. Two such factors cost at most $.223^{2n}$
  in absolute mean. With only scalar factors and at least one
  integrated edge the nonconstant operator cost is at most
  $q^{-2}$.
* With 34 the cost is at most $1/q$ pointwise by convolution.
  If 3 and 4 each have another edge it is at most $\eta^n/q$
  by their two slice norms. Otherwise integrate the leaf for
  $1/q$ and use the same estimates as above.
* The cycle replacement contributes $e^{o(n)}q^{-2}$ in pair
  $L^2$ by applying the pair operator to 1.
  For [clipping](CLIPPED_TRIANGLES.md) the absolute mean of
  any Q is at most $.17^n$ by bounding each retained coefficient
  by its eighth power divided by $.548^{7n}$ and summing.
  This also bounds the operator cost of every term containing
  a Q up to constant factors, by translation invariance and
  boundedness of all other factors on support. For pair RMS,
  choose one Q in each such term. If at most one pin is in
  its triangle, integrating the free variables gives the same
  absolute mean bound by translation invariance. Otherwise
  write $L_j$ for the fifth-power sum in Clipped triangles.
  If the two pins are the predictors, the absolute value is
  bounded by $\prod_i L_{x_i-y_i}$ with RMS below $.33^n$.
  If one pin is predicted, integrating the free predictor
  gives the mean bound $.222^n$. This suffices also for
  products of Q terms. We retain $.35^n$ in (2) since the
  uncorrected product includes scalar terms of order $1/q$.

For the mass estimate each nonempty graph has mean bounded by
$1/q$ by integrating the endpoints of one edge with the others
fixed. The corrections just estimated preserve the stated bound.

For any one of the six edges, written xy, on typical samples under J the following holds in uniform $L^2$ of z:
$$
 D_3(x,y,z)=H_{xy}H_{xz}H_{yz}/m+O(.40^n). \tag{3}
$$
The digit law of y minus x assigns probability
below .54 to zero and each other digit has mass below .24.
Its mean of $|h|$ is below .34 and its mean of the largest absolute
Fourier coefficient of $g(i)g(i-j)$ below .50. Thus by the law of
large numbers and AM–GM, $|h^{\otimes n}(x-y)|=O(.34^n)$ and
$Q_{xy}$ is identically zero on typical pairs. For the product
of six H factors the word 4 integral leaves the triangle up to
the indicated error: the other double edges give $.223^n$ in
$L^2$ and the triple edge costs $1/q$ by convolution in z.
For the retained sum the same estimates apply termwise to graphs
with a nonisolated fourth vertex. For clipping, a Q predicting
either pin in the triangle xyz costs $O(.33^n)$ by the RMS
fifth-power bound over z. The other triangles containing both
pins give zero or $O(.222^n)$ after integration in 4. Terms
with just one pin cost $O(.297^n)$ by Cauchy–Schwarz over word 4
and the one-fixed-variable bound.

Finally the cycle replacement in this triple slice has total
$L^2$ norm at most $e^{o(n)}\sqrt N/q^2$ by restricting the pair
operator to inputs constant on 4 and bounding Hilbert–Schmidt
norm by rank and operator norm. At fixed displacement the slice
norm is independent of the start. On typical displacements the
likelihood ratio of the J marginal to uniform is at most
$O((7\cdot .38)^n)$: at most .54 of the free digits are zero
and $.54^{.54}.24^{.46}<.38$. This costs a square root for the
norm, giving base at most $7\sqrt{.38}/T^2<.395$.
Markov's inequality now gives (3). These marginal bounds were checked separately for all six edges, so (3) holds simultaneously for every pairing.

## Exact projection onto singles

To compute S subtract **both** linear terms and a constant:
$$
 Z_{xy}=X_xX_y-m_x(y)(X_x+X_y)+E[X_xX_y].
$$
This has zero mean since $m_x(y)=(k-1)D_2(x,y)/N$. The projected
residual is unchanged. Against $Z_{uv}$ on our rectangle, the
raw pairing scaled by $N^4/k^5$ is bounded below by $-O(1/k)$:
the fourth entry is nonnegative and every other term uses bounded
lower densities and four distinct indices.

Let $B_{xy}(z)=(N/k)^3 E[Z_{xy}X_z]$. For typical rows,
$$
 B_{xy}= (k)_3 H_{xy}Y_{xy}/(k^3 m)+O_{L^2}(.40^n),\qquad
 Y_{xy}(z)=G_{xz}G_{yz}.
$$
Indeed integrate (3) to obtain $D_2(x,y)=H_{xy}/m+O(.40^n)$
by the typical h bound. At distinct z use (2), (3) and expand:
up to the stated error the bracket is
$H_{xz}H_{yz}-H_{xz}-H_{yz}+1$. At z=x or y the leading
repetition cancels exactly since $E X_xX_y=m_x(y) E X_x$.
The remaining scaled value is bounded, so these two points cost
$O(.40^n)$ in norm since $1/\sqrt7<.40$.

The linear Gram in mean-zero probability coordinates is $kL$ with
$L=I+(k-1)D_2*$, using normalized convolution. Extend L by identity
on constants. By (2),
$$
 L=I-\alpha Q^{\otimes n}+O_{\rm op}((T\cdot .18)^n),
 \quad Q_{ij}=Tg(i-j)/7,\quad \alpha=(k-1)/(mq),
$$
on mean-zero functions. Here $\alpha=o(1)$. The scaled single
projection subtracted from the raw pairing is exactly
$\langle B_{xy},L^{-1}B_{uv}\rangle$ by the inverse Gram formula.
Replace both B terms by their main terms projected off constants:
$\|Y_{xy}\|_2\le .704^n$ by Cauchy–Schwarz and the fourth moment
of g. Their constant coefficients are $h^{\otimes n}(x-y)$ and
its analogue. The aggregate error is $o(.306^n)$ because
$.40\cdot .704<.306$. Replacing the inverse by
$(I-\alpha Q^{\otimes n})^{-1}$ costs $o(.306^n)$ by the resolvent
identity and $.704^2 T\cdot .18<.30$. Restoring the constant
coefficients for this last inverse costs $O(.34^{2n})$.

For every positive integer r, the one-letter contraction
$E_i Y_a(i)(Q^r Y_b)(i)$ has absolute geometric mean under J
below .305, simultaneously with a finite set of upper envelopes.
Indeed Q has eigenvalues 1 off modes $\pm3$ and
$\beta=(T-5)/2$ there. Each contraction is affine in $\beta^r$.
The checker treats r from 1 through 39 and then bounds all larger
powers by the maximum absolute value at the endpoints
$\pm .842^{40}$. The law of large numbers on this finite list
bounds the corresponding n-site contractions by $O(.305^{n-2})$
on typical samples (the tag factors are bounded). The Neumann
series therefore leaves just the zeroth term $\mathcal F$ up
to $o(.306^n)$. This proves (1) with $c_n=((k)_3/(k^3m))^2$.

## What crossing forces on the same tuples

The checker takes the intersection of the typical conditions for
all six edges and all three contractions. This does not require
permutation invariance of J. For every pairing $ij|lm$ the proof
gives the more precise estimate
$$
 S_{ij,lm}=\frac{(k)_4}{k^5}D_4(x,y,u,v)
       -c_n H_{ij}H_{lm}\mathcal F+o(.306^n).
$$
Here we use full crossing of the fourth entries. All tag factors
are fixed and positive. All edges except xu have a positive
density of free digits with cyclic distance two or three, by the
verified marginal probabilities and the law of large numbers.
Thus their H factors tend to one, whereas $H_{xu}=1-g(2)$.
In particular on a set of J-product probability tending to one,
$$
 \frac{S_{xy,uv}-S_{xu,yv}}{\mathcal F}= -g(2)+o(1),
 \qquad
 \frac{S_{xy,uv}-S_{xv,uy}}{\mathcal F}=o(1).
$$
In the first identity $-g(2)$ is positive, approximately .692.
The difference survives **any** choice of the common fourth entry.
On the negative sign class of the star all three residual entries
are simultaneously positive at scale at least a fixed multiple of
$|\mathcal F|$. The negative mass needed to cancel in the original
rectangle cannot be supplied on this typical negative class.

## Verification and scope

The rational verifier uses the cubic bracket of Cycle extension.
For the one-site contractions $10^{-10}$ covers input and rounding
errors: g and T have derivatives below ten on the bracket, the
cosines below twenty, and all factors have magnitude below four.
The affine high-mode coefficient uses only products of four g
values and one doubled cosine averaged over 49 terms. Rounding
each affine coefficient and the scalar power to $10^{-12}$ costs
less than the padding (the high-mode coefficient has magnitude
at most one by projection). For the J bounds the 39/25 power
is enclosed by integer powering and bisection. Binary logarithms
are rounded outward via bit lengths after raising to power 1024.

The norm bound is general given the row covariance estimates.
The sign and growth tests use specific heptagon constants and
specific triples. They impose cancellations on the actual Schur
residual even for a completion of unrestricted rank. They do not
preclude those cancellations, or imply that all codes have the
given triples. No rate change follows.

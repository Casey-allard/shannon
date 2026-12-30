# High rank at one frequency, and why many frequencies are necessary

[Star rows](STAR_ROWS.md) built exact pair swaps at theta rate for
the cycle triples, leaving entry signs and the three pairings open.
Its final test excludes small rank within a specified operator budget.
Here we actually supply the exponential rank, then remove the rank
hypothesis from a new obstruction. Unlike bucket 142 we test specific
conditional averages without inferring a pointwise floor from them.
The final test couples the starting positions to the displacements,
a dependence absent in the earlier common-frequency envelope.

Use the same k and uniform measures. With the star K from that proof,
write the ordered density on four distinct separated words as
$$
 D_4+100k(KK^*+V+E). \tag{1}
$$
The first term is the bounded cycle density. The corrections below
vanish in sum on forbidden tuples, including repeats. All finite
inequalities use [the rational checker](../checks/cycle_extension.py).

## A positive supplement that passes the quarter test

One construction with exact swaps, PSD and the same moments through
triples passes both of the following tests simultaneously for every
fixed pair of separated displacements a,b. Write the tuple as
$(x,x+a,y,y+b)$. Average (1) on any nonempty fiber of

* any linear map of $y-x$ of rank at most $n/250$ over the field
  of seven elements, or
* any coordinate projection of $y-x$ of size at most $13n/50$.

These averages are uniformly positive for large n, including the
quarter-coordinate tests. The construction is still signed.

In what follows every correction is in the cut $12|34$. Put
$c=1.264/49<T^{-3}$. In Star rows the error E for the original
star can be made $O(\operatorname{poly}(n)c^n)$: replace the
one-site extension on face 13 by the certified table. It was found
by minimizing the matrix norm subject to the face equalities,
then rounding the free entries. The checker reconstructs the table
using simultaneous translation and reflection. On the face it
uses the exact F up to the cubic bracket and rounding, with raw
norm error at most $49\cdot10^{-6}$ as before. The norm of the
integer approximation divided by a million is below 1.263.
The marginal cost $(.223\cdot .105)^n$ also fits.

Let j,l denote digits, $h=g*g$, and let $B$ be the following
matrix, indexed by the circular distances of j,l from zero:
$$
 B=\frac1{1000}
 \begin{pmatrix}
 340&28&20&33\\28&87&25&51\\20&25&62&15\\33&51&15&41
 \end{pmatrix}.
$$
It is positive definite before expansion to seven letters. The
expanded matrix has raw norm below .381 and row means below .073.
For every shift t it satisfies
$$
 B_{jl}\ge |h(j)h(l)|,\qquad
 5B_{jl}\ge |E_i g(i)g(i-j)g(i-t)g(i-t-l)|.
$$
Take the sum of two PSD kernels on displacements
$$
 L(a,b)=1.53^n\prod_i B_{a_i b_i}
       +1.01^n\prod_i u_{a_i}u_{b_i},\qquad
 u_j=r_j^4/.546^3,
$$
where $r_j$ is the maximum Fourier magnitude of $g(i)g(i-j)$
as in Star rows. Both one-site kernels including their scalars
have uniform operator norm below .084. Center L in both variables
under the probability proportional to H, then multiply by $H(a)H(b)$
to get V. This preserves PSD, symmetry within each pair and zero
one-word averages. The change from $H(a)H(b)L(a,b)$ after scaling
by k is uniformly $o(1)$ since $1.53\cdot .073 T<1$ and
$1.01(\max u)(E u)T<1$. Also $\|V\|=O(.084^n)$.

To impose support expand the centering. Before exterior H factors,
each resulting term is a bounded multiple of a tensor power with
one-site norm at most .084. Indeed averaging against H means a
difference of contractions against 1 and g divided by $1-1/q$,
and both one-site vectors have norm at most one. Replicate on
any missing displacement. For a one-site kernel J so obtained,
extend on the 13 face by
$$
 J(x_2-x_1,x_4-x_3)g(x_1-x_3).
$$
In start and displacement coordinates this is a tensor product,
of norm at most $.084/T<c$. The other cross faces follow by
reversing orientations. Use the four-face denominator argument
of Star rows separately for these finitely many terms, subtract
the extensions with exterior H factors, then restore marginals
of the sum by the same lemma. Symmetrize within the cut. As a
result $\|E\|\le\operatorname{poly}(n)c^n$ including the original
star error. The mixed-square proof applies since V is PSD.

On either fiber the error after scaling costs
$O(k\operatorname{poly}(n)Nc^n7^{13n/50})=o(1)$ by character expansion.
The fraction of forbidden tuples is at most
$4(3/7)^n7^{13n/50}=o(1)$. The linear test follows as before:
put $R=\prod_i r_{a_i}r_{b_i}$. If $R\le .546^{2n}$ the total
star loss after scaling is negligible. Otherwise the second term
of L dominates all $7^{n/250}R$ since the product of u factors is
$R^4/.546^{6n}\ge R$. For the coordinate test the fixed sites cost
at most $5B_{jl}$ each and free sites at most $B_{jl}$ by the
displayed inequalities, after removing the common H factors.
The first term dominates since $1.53^{50}>5^{13}$. Thus in both
cases the bounded positive baseline on separated tuples suffices.

## A test that counts frequencies without restricting rank

Allow arbitrary V, even signed, in (1), with
$\|V\|\le e^{o(n)}q^{-2}$ and $\|E\|\le e^{o(n)}q^{-3}$.
Translate all four words together and average. This preserves
the bounds and any pointwise nonnegativity. In start and
displacement coordinates the averaged V acts separately at each
translation character on starts. Each such block can have full rank.
Nonnegativity requires at least $1.03^n e^{-o(n)}$ nonzero blocks,
even among characters supported on **any prescribed** set of
$m=\lfloor 8(n-2)/13\rfloor$ sites. In particular the construction
above fails since its V has only the constant block. The error E
is unrestricted in frequency.

To prove this, reserve two other sites with displacement patterns
$(2,0)$ for a and $(2,2)$ for b. On the m sites draw digits j
independently for the two pairs with probabilities and shifts
$$
 p=(12,20,0,3,3,0,20)/58,\qquad s=(0,0,0,1,4,0,1).
$$
The displacement is $-j$ and the start is $t-s_j$ with t uniform
and shared between the two pairs, independently at each site.
Everywhere else starts are independent uniform and displacements
are zero except on the reserved sites. Test with the additional
positive weight $1/(H(a)H(b))$, bounded since both displacements
are separated. This test is invariant under common translation.

The expectation of the weighted $KK^*$ is
$$
 h(2)^3\eta\ d^m\,(\eta^2)^{n-m-2},\qquad
 d=E_i\left(\sum_j p_j g(i-s_j)g(i-s_j-j)\right)^2>.284 .
$$
Indeed the two reserved sites give the negative factor, shared
starts give the mean square and all other sites give $\eta^2$.
Its absolute value is at least a constant times $A^n$, where
$A^{13}=.284^8\cdot .582^{10}$. Since $TA>1$ the scaled signal
dominates the bounded baseline.

Under independent uniform starts the shared shifted coordinates
are imposed by multiplying by the sum of the $7^m$ characters
of the difference of the shifted starts on those coordinates.
Each term factors into two tests with opposite phases on starts,
and phases of modulus one depending on displacement. In uniform
pair measure the product of their norms is bounded by
$$
 O(1)\,L^m 7^{n-m},\qquad L=7\sum_j p_j^2 .
$$
This is just the squared density norm of one displacement law
with the bounded reciprocal H factors. Thus each term tests only
one block, with this norm cost. Write $B_0^{13}=L^8 7^5$.
All errors together cost at most
$e^{o(n)}7^m B_0^n/q^3=o(A^n)$ before scaling. The V terms
cost at most $e^{o(n)}B_0^n/q^2$ per active block. The checker
verifies
$$
 (A/B_0)^{13}T^{39}>7^8,\qquad
 (A/B_0)^{13}T^{26}>1.03^{13}.
$$
This proves the count. In fact the sum of block norms on each
such set must be at least a constant times $(A/B_0)^n$.

This excludes all supplements in this norm budget that only use
displacements, including arbitrary rank and arbitrary corrections
on the error scale. It does not exclude a supplement depending
jointly on relative starts and displacements, a larger norm, or
other triples. No equality between the three pairings was needed.

## Every completion of the cycle triples

In fact the norm budget can be derived. Use the cycle k above
and write D for any nonnegative symmetric fourth completion of
those triples satisfying the size equations, support and full PSD.
Average over translations. Put $\Delta=(D-D_4)/k$, let J project
onto constants on the latent word, and define
$$
 R=\Delta-\tfrac12 K(I-J)K^*.
$$
For **every** prescribed m-site set, at least $1.03^n e^{-o(n)}$
translation blocks supported there have a positive eigenvalue of
R greater than $q^{-3}$. Here and below we mean the common-translation
average of the completion. This concerns additional covariance
beyond a fixed fraction of the mixed requirement. No rank condition
is imposed. The existence of such a completion remains unknown.

### Upper bound from repeated terms

For unit symmetric H-row-centered f supported on separated pairs,
take $Z_x=\sum_y f(x,y) X_x X_y$ as Gram vectors, following the
row test in [G206](../G206.md#review). Adjacent rows are orthogonal.
Tensor them with unit $w_x$ orthogonal on distinct separated words
with handle overlap $1/\sqrt q$, as in [Row dilation](ROW_DILATION.md#the-error-is-unavoidable-for-this-entire-tensor-construction).
Now **all** different rows are orthogonal after tensoring.
Contract against the handle to get
$$
 \|P_f\|^2\le q\sum_x\|Z_x\|^2
 =q\left((k)_2 E_2 f_{12}^2+(k)_3 E_3 f_{12}f_{13}\right)
 =O(q k^2).
$$
The last estimate uses bounded pair density and the triple estimate
in Cycle extension. This inequality is valid for actual codes as
well, with their own moments. Subtraction of the bounded cycle
form gives $\langle f,\Delta f\rangle\le e^{o(n)}q^{-2}$ since the
difference of forms is $k(k)_4\langle f,\Delta f\rangle$.

### Lower bound from mixed terms

For this f the full Gram must dominate its projection on mean-zero
singles. The mixed estimate in Star rows and the linear upper
estimate there give
$$
 \|P_f\|^2\ge \tfrac12 k^5\|(I-J)K^* f\|^2-o(k^2).
$$
Indeed take the unit linear test in this direction if nonzero,
use $(a+b)^2\ge (2/3)a^2-2b^2$, and absorb normalization tending
to one. Subtract the original $O(k^2)$ cycle form and divide by
$k(k)_4\le k^5$ (dividing the error by the actual denominator).
Thus $\langle f,Rf\rangle\ge -e^{o(n)}q^{-3}$. Dropping J here
without accounting for the constant would be unjustified.

Both bounds extend to arbitrary unit tests. Symmetrize and restrict
to allowed pairs, then project in H measure onto the centered space.
The norm changes by at most a constant since H is comparable to one
on its support. The removed additive part $u(x)+u(y)$ on that
support has $\|u\|_2=O(1)$ because its squared H norm is
$2\langle u,((1-1/q)I+H*)u\rangle$ and $H*=J-G*$.
All cross terms with $\Delta$ vanish by zero marginals. For the
star, applying $K^*$ to an additive part costs
$O(q^{-2}+.105^n)$ by the one-endpoint bound in Star rows.
Multiplication by $O(.223^n)$ therefore changes its quadratic
form by $O(q^{-3})$. This proves the claimed extension.

### Counting the extra directions

In the shifted test replace $100k$ in (1) by $k/2$ and decompose
$2\Delta=KK^*+2R-KJK^*$. The last term is confined to the constant
translation block and has norm $O(.223^{2n})$. Split off from R
its eigenvalues greater than $q^{-3}$, separately in each block.
Their operator norm is at most $e^{o(n)}q^{-2}$ by the upper bound.
The remainder has norm at most $e^{o(n)}q^{-3}$ by the lower bound.
Apply the frequency count, charging at most one additional block
for the constant term. This proves the result.

Even for the pentagon the row inequality and mixed projection are
necessary. The numerical separation here uses the specific heptagon
profile and the certified constants. The conclusion does not
exclude an exponentially broad correction, nor does it apply
automatically to a different choice of triples.

## The full Schur residual for both triple laws

The frequency test has a stronger interpretation that also applies
to the different [clipped triples](CLIPPED_TRIANGLES.md). Keep the
same k, with $k/q\to0$ as in Star rows. For either set of lower
moments consider **any** nonnegative fourth completion satisfying
PSD, support, repeats and size. Average by translations first.
Project the ordered pair Gram vectors onto the orthogonal complement
of the span of singles. On uniform pair space write S for the Gram
form of these residuals with normalization
$$
 \langle f,Sf\rangle=k^{-5}\|(I-\Pi)P_f\|^2,\quad
 P_f=\sum_{x\ne y} f(x,y) X_xX_y ,
$$
where $\Pi$ projects onto singles. This is the actual Schur residual,
not the difference R defined earlier. Every prescribed set of m
sites must have at least $1.03^n e^{-o(n)}$ nonconstant translation
blocks supported there with $\|S_\xi\|>q^{-3}$.

### Two estimates on the lower moments

First $\|S\|\le e^{o(n)} q^{-2}$. For cycle triples this follows
from the row bound above since additive functions project away.
For clipped triples center every row under its conditional
one-point law d as in [Row dilation](ROW_DILATION.md#conditional-spectrum).
This subtracts only singles from $P_f$ by fixed size and costs
constant norm on allowed pairs. The conditional covariance estimate
there gives
$\sum_x\|Z_x\|^2\le O((k/N)^2)\sum_{x,y}|f(x,y)|^2=O(k^2)$
for unit f, since each squared row equals its pin probability
times its conditional second moment. Use the same handle contraction.

Second the Gram of mean-zero linear tests $S_t=\sum_z t(z) X_z$
is $k(I+o(1))$ uniformly in probability norm. This was proved in
Star rows for cycle triples. For clipped triples the conditional
spectrum proof in Row dilation gives, at each fixed x,
$D_3(x,y,z)=a H_{xy} H_{xz}+O_{\rm op}(q^{-1})$ as an operator
on y,z with bounded a. Average x. The first term acts on mean-zero
functions with norm $O(q^{-2})$ by two G convolutions, proving
the claim since $k/q\to0$.

### Summed mixed signal

Use the same shifted tests as before. For each character on the m
sites let $f_\xi$ on the first pair be its displacement probability
density relative to uniform, divided by H, times the character of
the shifted start. Use $f'_\xi$ on the other pair with the same
phase convention and its own reserved pattern. The test sums
sesquilinear pairings (conjugating the first factor). The density
is zero off the indicated displacements. Norm products are
$O(B_0^n)$ as above. Write $a_* =d^{8/13}\eta^{10/13}\ge A$.
For each side the squared norms of $K^*f_\xi$ summed over all these
frequencies equal constant multiples of $a_*^n$ up to bounded
floor factors, by using the same reserved pattern twice. Their
cross sum is negative of order $a_*^n$ by the previous calculation.
The zero-frequency terms have negligible size: in each amplitude
the m shared digits now give $|\sum p_j h(j)|<.16$ per digit
and the other free digits give $\eta$. The checker verifies the
strict exponential comparison.

For nonzero frequencies the mixed functional
$k^{-3}\langle S_t,P_{f_\xi}\rangle$ on unit linear characters
is represented by $K^*f_\xi$ up to aggregate Euclidean error
$o(a_*^{n/2})$ on the list of frequencies. Only the matching
character can contribute by translation. Here are the details.

* Repeats contribute $O(1/k)$ per frequency since the tests have
  bounded mean absolute value and the pair law is bounded.
  Linear G terms in $H_{12}H_{13}H_{23}$ cost $O(1/q)$ by
  convolution against a unit character, also bounded pointwise
  by $1/q$ after convolution. The term constant in 3 vanishes.
  Both errors suffice since $7^8<T^{26} A^{13}$. Normalizing
  scalars tending to one, including $(k)_3/k^3$, cost a relative
  $o(1)$ on the main list.
* For cycle triples the remaining integrated graph errors from
  Star rows cost $O(q^{-3/2})\|f_\xi\|_2$ per frequency. This
  uses the distinct term certificate before centering. Their
  total squared error is negligible by $7^8 B_0^{13}<T^{39} A^{13}$.
* For clipped triples use the two-pin expression with the first
  pair fixed. After removing the common normalizer, the density
  in the third variable is
  $H_{12} W(E W-G*W)+O_{L^2}(.297^n)$. The convolution costs
  $O(1/q)$ in $L^2$. For nonconstant terms the factor $E W$
  can be replaced by one at cost $O(.54^n)$ in $L^2$:
  $E W-1=O(.583^n)$ by the G autocorrelation, zero mean of
  $Q_{12}$, its forbidden truncation and the other two bounded
  orientations, while $\|W-1\|_2=O(.781^n)$. The latter two
  orientations of Q have $L^2$ cost
  $O((.781\cdot .222)^{n/2})$ by their supremum and absolute
  mean estimates. For the remaining $Q_{12}$, including its
  support restriction, use the product supremum bound from
  Clipping. The one-digit factor is
  $L_j=\sum_t a_{jt}^5/.548^4$. Its p-average is below .30
  and maximum below .781. Thus the weighted mean of its norm
  costs at most $.30^m .781^{n-m}=o(A^{n/2})$.
  These $L^2$ estimates enter **once**, by Parseval in the third
  word at fixed displacement and then the triangle inequality
  for the list over displacements. The shifts only multiply list
  entries by phases. No factor counting characters is needed.

### Positivity forces the residual

Explicitly let $kL$ be the linear Gram on mean-zero tests and
$b_f$ represent the functional $k^{-3}\langle S_t,P_f\rangle$
there. For nonconstant frequencies the constant projection vanishes
by translation. Thus
$$
 k^{-5}\langle\Pi P_f,\Pi P_{f'}\rangle
 = k^{-5}\langle k^3 b_f,(kL)^{-1} k^3 b_{f'}\rangle
 = \langle b_f,L^{-1}b_{f'}\rangle.
$$
Since $\|L^{-1}-I\|=o(1)$, Cauchy–Schwarz shows that the cross sum of
the projections onto singles, divided by $k^5$, is therefore
negative of order $a_*^n$ over nonzero frequencies. At zero the
projection onto constants costs $O(1/k)=o(A^n)$ by the pair
marginal and the bounded first absolute moments of the tests.
The **full** cross sum is nonnegative: summing characters enforces
the shifted-start equalities with positive weights, and all Gram
entries including repeats are nonnegative. Hence the residual
must supply $\Omega(a_*^n)$. The zero block alone contributes
at most $e^{o(n)}B_0^n/q^2=o(A^n)$, and blocks below the stated
threshold together cost $O(7^m B_0^n/q^3)=o(A^n)$. The norm
upper bound per remaining block proves the asserted count.

For example the translation orbit of a single genuine code cannot
realize either exact lower law here. On the uniform translation
space each character has multiplicity one and the singles already
occupy every character by the linear Gram estimate, so S would
vanish. This is not an obstruction to arbitrary codes at this
rate: the prescribed triple profiles and uniform control on the
linear spectrum have not been derived for them.

## Direct separation on genuine codes

Here is a quantitative comparison without an assumption on the
spectrum of the code. Unlike bucket 42's bispectrum entropy test
it uses a signed angle after fixing phases, and unlike bucket 65
it makes no restriction on the translation stabilizer.

For any nonempty code C of size k form the two lists
$$
 U_\xi=k^{-5/2}P_{f_\xi}(C)\,\omega_\xi,\qquad
 V_\xi=k^{-5/2}P_{f'_\xi}(C)\,\omega_\xi
$$
on all the tested characters including zero. Use the same arbitrary
unit phases in both lists. Their real inner product is nonnegative
by orthogonality of characters and the positive shifted test.
One natural phase is the conjugate phase of the corresponding
single sum $S_\xi(C)$ (arbitrary at zero amplitude). Then each
entry on a nonvanishing mode is exactly
$$
 \frac{\overline{S_\xi(C)}P_{f_\xi}(C)/k^3}
 {|S_\xi(C)|/\sqrt k},
$$
the normalized mixed measurement on the translation orbit.

Let u,v be the corresponding target scalar lists of coefficients
of $K^*f_\xi,K^*f'_\xi$ against matching unit characters.
The two reserved coordinates contribute $h(2)\eta$ and $h(2)^2$,
so $v=(h(2)/\eta)u$. After normalizing by their respective target
norms the targets are opposite unit vectors. Necessarily
$$
 \max\left\{\frac{\|U-u\|}{\|u\|},\frac{\|V-v\|}{\|v\|}\right\}
 \ge 1/\sqrt2 .
$$
Indeed for $a=U/\|u\|$, $b=V/\|v\|$, $e=u/\|u\|$ we have
$\|a+b\|\ge\|a-b\|$. The sum of the squared errors is at least
$(\|a-b\|^2+\|a-b-2e\|^2)/2\ge 1$.
This comparison applies to every code and every allowed site
choice. For the two prescribed laws the projected lists differ
from these targets by relative $o(1)$ by the aggregate mixed
estimate (at zero the normalized constant projection is
$O(k^{-1/2})$). This strengthens the exact-orbit exclusion to a
fixed relative separation. The absolute target norms decay.
Nothing here forces arbitrary high-rate codes to approximate these
two normalized lists. In particular agreement of averaged pair
profiles cannot substitute for such a statement.

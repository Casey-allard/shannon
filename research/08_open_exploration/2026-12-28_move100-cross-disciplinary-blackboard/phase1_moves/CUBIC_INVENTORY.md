# Recovering cubic choices from one rational norm

[Phase trace](PHASE_TRACE.md) retained whole ideals.
[Prime lines](PRIME_LINES.md) used prime absolute norm and discarded
zero cubics. We compute the cubic choices for composite norms, then
use the zero cubics to measure exactly the rank lost on products.
The distinction from B51 is a common polynomial on the entire
frequency space, with integral line data. This is a necessary test
for arbitrary lengths. The [projection lift](LOCAL_PHASES.md) still
requires higher digits.

## Input and output

Take mass M prime to seven. A code can always lose at most one
word to achieve this. Push its ordered difference counts along v
to cyclic counts g of total $M^2$. For a candidate table use the
same operation. Put $\zeta=\exp(2\pi i/7)$, $K=\mathbb Q(\zeta)$,
$F=K^+$, $\pi=\zeta-1$ and
$$
 B=\sum_jg_j\zeta^j,\quad N=N_{F/\mathbb Q} B,\quad
 T=\mathrm{Tr}_{K/\mathbb Q} B=7g_0-M^2.
$$
Assume integral symmetric g. Require B totally positive and even
valuation at every conjugation-fixed prime of K. Its residue is
already $M^2\bmod\pi$. These conditions are necessary and sufficient
for a signed integral histogram h of mass M with autocorrelation g.

For each $p\mid N$ with residue $1,2,4\bmod7$, put
$$
 f=\operatorname{ord}_7(p),\qquad e_p=v_p(N)/f,\qquad
 4p=a^2+7b^2,\qquad w_p=fb/(3a)\in\mathbb F_7 .
$$
The sign of w is immaterial. The exact set of $\sum j^3h_j\bmod7$
for centered signed h is the following sum of sets in $\mathbb F_7$.
$$
 6M\sum_p \{(2i-e_p)w_p:0\le i\le e_p\}.                 \tag{1}
$$
Feasibility must be checked first. For instance a prime of residue
six has three separate fixed primes in K.

If $6T<(M+7)^2$ the formula is also exact for nonnegative h.
Indeed Parseval gives $7\sum h_j^2=M^2+T$. A negative entry would
force $\sum h_j^2\ge1+(M+1)^2/6$. For a full candidate on $7^n$
points with origin count M, nonnegative powers and total $M^2$,
the sum of T over projective directions is $7^nM-M^2$. Thus at most
$6(7^nM-M^2)/(M+7)^2$ directions can miss this guarantee. The fraction
is exponentially small at positive rate. Exceptional directions may
still carry decisive rank.

## Derivation

The [seventh cyclotomic field](https://www.lmfdb.org/NumberField/6.0.16807.1)
has class number one. Its Minkowski bound
$(4/\pi_{\rm circ})^3(6!/6^6)\sqrt{7^5}<5$ leaves only 2,3,4 to
exclude as ideal norms. The residue degrees at 2 and 3 are 3 and 6.
Here $\pi_{\rm circ}$ is the usual circle constant. For primes away
from seven the residue degrees follow by factoring the seventh
cyclotomic polynomial over the residue field, where Frobenius acts
on the roots by exponent p.

Choose an ideal I with $I\bar I=(B)$ by halving each fixed exponent
and dividing each conjugate pair's common exponent arbitrarily
between its two primes. For a generator u of I the unit
$B/(u\bar u)$ in [F](https://www.lmfdb.org/NumberField/3.3.49.1)
is totally positive. It is a square. Indeed $\zeta+\zeta^{-1}$
has polynomial $x^3+x^2-2x-1$, and the signatures of its three
conjugates are the permutations of $(+,-,-)$. With $-1$ they
realize all eight signatures. Dirichlet's unit theorem gives exactly
eight classes modulo squares. Correct u by the square root to obtain
$A\bar A=B$, then choose the sign giving residue M. In an integral
seven-coefficient presentation of A, adding the same integer to
all entries adjusts the total to M. Autocorrelation now equals g
by the six conjugate evaluations and the total. Translate to center
uniquely since M is invertible. Conversely every such histogram
yields an ideal of this form.

Reduce $\zeta\mapsto\exp(t)$ in $\mathbb F_7[t]/(t^4)$, valid since
$\Phi_7(X)=(X-1)^6$ modulo seven. Write
$\lambda(u)=[t^3]\log(u(t)/u(0))$ for elements prime to $\pi$.
Truncated series give additivity on products and
$\lambda(\sigma_j u)=j^3\lambda(u)$ under $\zeta\mapsto\zeta^j$.
For a unit u, $u/\bar u$ is a signed seventh root by the
[Parseval argument](PHASE_TRACE.md). Thus $2\lambda(u)=0$.
So $\lambda$ is well defined on ideals prime to $\pi$ via generators.
For centered h it equals $\sum j^3 h_j/(6M)$.

For clarity the descent to a rational integer uses
$\tau=\zeta+\zeta^2+\zeta^4-\zeta^3-\zeta^5-\zeta^6$.
Squaring gives $-7$ and the first four signed moments modulo seven
are $0,0,0,6$, so $\tau(t)=t^3$. The field
[$E=\mathbb Q(\tau)$](https://www.lmfdb.org/NumberField/2.0.7.1)
has Minkowski bound $2\sqrt7/\pi_{\rm circ}<2$. The primes in
(1) split there since Frobenius fixes the two triples. A prime
generator $(a+b\tau)/2$ therefore gives the displayed representation
of $4p$ and logarithm $b/a$. Its conjugate negates that value.
For a prime P of K over p the relative norm to E is a quadratic
field prime raised to f. Taking this norm multiplies the logarithm
by three since $1,2,4$ all have cube one modulo seven. Hence
$\lambda(P)=\pm w_p$. Fixed primes give zero by conjugation.
Since $N_{K/\mathbb Q}(B)=N^2$, the common exponents summed once
per conjugate pair over p total $e_p$. Independent divisions give
exactly (1).

Count $L=\sum_{w_p\ne0} e_p$. Each active copy adds two opposite
choices. Adding such a pair to a proper nonempty subset increases
its size by at least one since no nonzero translation fixes that
subset. Thus (1) has at least $\min(7,L+1)$ elements. Its square
is forced exactly for $L\le1$, including the forced zero at $L=0$.
This criterion is sufficient throughout for feasible nonnegative
histograms and necessary under the positivity guarantee.

## Rank at every product length

For a centered code write $P(v)=\sum_x(v\cdot x)^3$. Consider the
evaluation of homogeneous sextics on directions where the line
data force the cubic square. This includes the directions with
$L\le1$. A compatible square must give the prescribed values.
This is a linear test followed by polynomial squareness and the
remaining inventory checks.

Suppose the mass has only prime divisors of residue 3,5,6, so even
at frequency zero the rational amplitude M has no active copies.
Assume $P\ne0$, the $L\le1$ directions give full sextic rank, and
the $L=0$ directions give full ranks in degrees one and two and
codimension one in degree three. On k identical blocks of dimension d,
the exact rank is
$$
 \binom{dk+5}{6}-\binom{k}{2}.
$$
This holds both for signed forcing and for nonnegative forcing.

Indeed line powers multiply, so L adds. With Z the cone $L=0$
and W the cone $L\le1$, signed forcing allows one arbitrary W
block and Z everywhere else. Both cones contain zero and are
stable under scaling. Pure degree-six components separate by setting
all other blocks to zero. The remaining multidegrees separate by
independent nonzero scalings because their individual degrees are
0 through 5. Full sextic rank on W implies full lower ranks by
multiplying a putative equation by a monomial. For each multidegree
choose the largest degree block to range over W. All others have
degree at most two except in type $(3,3)$. Thus tensor evaluation
is injective except in that type. There either block can range
over W, leaving exactly the intersection of the two kernels,
spanned by $P(v_i)P(v_j)$ since P spans the cubic kernel on Z.
These products remain invisible even under nonnegative forcing.
Independently reflect the blocks. The product cubic becomes
$M^{k-1}\sum_i\pm P(v_i)$. Its square can be sign independent only
if all pair products vanish, by summing against each sign pair.
This proves both ranks.

The [checker](../checks/cubic_inventory.py) finds 1,301 signed
square-forcing lines among 2,801 for the pinned 367 seed. Just
125 prime-norm zero lines have ranks 5,15,34. Another 969 prime-norm
lines have sextic rank 210. Here $367\equiv3\bmod7$. This gives
the hypotheses at d=5 without searching any product. Rationality
of the mass alone would not justify the zero-frequency step.

For a general table the cubic test itself respects products.
If each factor admits a common cubic and nonnegative line choices,
convolve the chosen histograms, using the point mass of the correct
total on zero blocks. The resulting cubic is the sum of the factor
cubics weighted by the other masses. Conversely for the above mass
condition, restricting to an axis divides back by the other masses
by [projected divisibility](PAIR_DESCENT.md). This works even if
the candidate tables have no global realization. Thus merely taking
powers cannot amplify a passed cubic test into a contradiction.
An upper bound still needs a restriction across candidate tables
at growing lengths.

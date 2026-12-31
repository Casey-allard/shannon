# Exact hard-shift cancellations with simultaneous phases

[Phase loss](PHASE_LOSS.md) used a single first-digit character.
Its correlation at the two adjacent first-digit shifts was large
and negative. We can instead require zero correlation on every
nonzero hard shift and retain the exact capacity gap. Use an
orthogonal sum with the same codes on shared suffix blocks.

Put $T=7c/(1+c)$, $c=\cos(\pi/7)$, $q=T/7$, $M=T^n$,
$N=7^n$, $b=\log(7/3)$ and $L=\Theta(C_7)$. Define
$$
 a=\frac{\log(3T/7)}{\log(7/T)},\qquad
 s_*=\tfrac12(1-a)\log T .
$$
Here $a=0.471392\ldots$ and $s_*=0.316969\ldots>b/4$.

## Statement

For any fixed $0<s<s_*$ consider real signed arrays f on
$\mathbb F_7^n$ with unnormalized Fourier transform A satisfying
$$
 A(0)=M,\qquad \max_{j\ne0}|A(j)|\le M e^{-sn},\qquad
 \sum_y f(y)f(y+d)=M\,1_{d=0}
 \quad(d\in\{0,\pm1\}^n).
$$
Then the minimum of the [phase loss](PHASE_LOSS.md) satisfies
$$
 \lim_n\left(1+\min_f D(f)/M\right)^{1/n}=T/L .
$$
Only hard correlations are prescribed. The other correlations
may have either sign. Every feasible f satisfies $Kf=\mathbf1$
automatically. Indeed $f^\top K f=M$, and the constant frequency
alone contributes $M^2(1+2u)^n/N=M$ in the PSD expansion.

For $h=f/\sqrt M$ put $E(h)=\sum_{x\sim y}h(x)^2h(y)^2$ including
equality. The previous simplex argument gives $1/\alpha_n\le E(h)$,
and $ME(h)/2\le1+D(f)/M\le3+2ME(h)$.
It suffices to construct h with $E(h)\le L^{-n} e^{o(n)}$.
A uniform exponential lower estimate on normalized loss in this
narrower domain would prove strictness. An explicit subexponential
normalized loss would prove equality. Neither estimate follows
from this construction, which uses good codes as input.

## Terminal array

Use unitary Fourier coefficients for h. On d letters choose a
real unit vector z with hard correlations $1_{\delta=0}$, squared
constant coefficient $q^d$, every other squared coefficient at
most $2/7^d$, and $\|z\|_\infty^2=O((d+1)/7^d)$.
Use the [tracial law](../../2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/TRACIAL.md#a-probability-row-and-an-exact-triangle).
Set $\rho=7/(2(1+c))-1$. The spectral probabilities at nonzero
j are $7^{-d}(1-(-\rho)^{n_3(j)})$, where $n_3$ counts digits
$\pm3$. The character sum including DC is
$$
 1_{\delta=0}+q^d\left(1-\prod_i g(\delta_i)\right),\qquad
 g(t)=q^{-1}1_{t=0}-\cos(6\pi t/7)/c .
$$
Here $g(0)=g(\pm1)=1$, and $0<\rho<1$. Take positive DC and
an independent random sign on the square roots for each conjugate
pair, shared by its two members. At any point the sum of squared
Rademacher coefficients is at most $2/7^d$. Hoeffding and a union
bound over $7^d$ points give the asserted supremum.

## Disjoint Fourier supports

Take $k=\lceil an\rceil$. Use a common partition from the right
into blocks of length $r=\lfloor\sqrt n\rfloor$, with a possible
shorter block at the left. Use the same maximum length-r code in
each complete block. For $1\le i\le k$ let $h_i$ be the tensor of

* the unit constant vector on the first $i-1$ digits,
* $\sqrt{2/7}\cos(6\pi x_i/7)$ on digit i,
* an L2-normalized signed indicator of a separated suffix set.

Fix any suffix fragment up to the next boundary to zero and
use the common code independently on every remaining complete
block. The suffix cardinality $m_i=\alpha_r^{\lfloor(n-i)/r\rfloor}$
is $L^{n-i}e^{o(n)}$ uniformly in i. Choose one independent
sign per suffix word. By real and imaginary Hoeffding bounds
some choice makes all unnormalized signed character sums at
most $\sqrt{12nm_i}$ before L2 normalization. The union bound
is $4\cdot7^{n-i}e^{-3n}<1$ for each i.

Take $h_{k+1}$ constant and unit normalized on the first k
digits tensored with z on the remaining $n-k$. Put
$$
 w_i=(1-q)q^{i-1}\ (i\le k),\qquad w_{k+1}=q^k,\qquad
 h=\sum_i\sqrt{w_i}\,h_i .
$$
The first nonzero Fourier digit of layer i is at i and equals
$\pm3$. The terminal layer has zeros on the first k digits.
All translated cross inner products vanish by disjoint spectra.
The DC coefficient is $q^{n/2}$, as needed.

For a nonzero hard shift whose last changed digit is j, all
earlier layers have zero correlation by suffix separation. If
$j>k$ the terminal layer vanishes too. Otherwise layer j has
correlation $-c$, and all later layers have correlation one.
The total is $-c(1-q)q^{j-1}+q^j=0$.

For a nonzero frequency the squared coefficient divided by the
squared DC coefficient is bounded in layer i by
$$
 \frac{w_i}{2q^n}\frac{12n}{7^{n-i}}
 =\frac{6n(1-q)}q T^{-(n-i)} .
$$
In the terminal layer the bound is $2T^{-(n-k)}$. This proves
the required bias for large n. The domain is then compact and
nonempty.

## Why common suffixes matter

Let $E_{ij}$ be the probability of confusability under independent
draws from $h_i^2$ and $h_j^2$. For $i\le j\le k$ the second draw
is uniform on its first $j-1$ digits. On every complete block
after j the draws must coincide. These tests are independent.
Therefore
$$
 w_j E_{ij}\le (1-q)(3q/7)^{j-1}/m_j
 \le L^{-n} e^{o(n)}
$$
since $3qL/7\le3T^2/49<.675$. Translating the codes independently
would instead give mean collision $(3/7)^n$ even for the first
two layers. This would lose exponentially.

For the terminal layer, the uniform supremum estimate gives
$$
 w_{k+1} E_{i,k+1}\le O(n)q^k(3/7)^n\le O(n)T^{-n}
$$
including the terminal self-pair. Finally $h^2\le(k+1)\sum w_i h_i^2$
pointwise. Squaring in the nonnegative conflict form costs at
most $(k+1)^2$. Summing the pair estimates proves the result.

This argument uses [the midpoint transfer](../../2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/PRIORITY.md)
only to choose a bias benchmark. It does not give the corresponding
bias for a physical code obtained by rounding $h^2$. At $s=b/4$
it rules out any proof of a strictly smaller *signed* growth
exponent based only on the above conditions without also proving
an unrestricted gap. The signed arrays can have negative entries.

## A guard digit improves the exponent beyond the full transfer line

In fact the theorem holds for every fixed
$$
 0<s<s_{**}=(1-a/2)\log(T)/2=0.458300\ldots>b/2.
$$
Take $k=\lceil an/2\rceil$. The terminal self-pair still costs
at most $O(n)q^{2k}(3/7)^n\le O(n)T^{-n}$. The earlier estimate
for interactions between the terminal layer and the first few
layers is now too large. A translation average of two independent
unit masses gives $(3/7)^n$, but does not bound each placement
from below. Choose terminal phases to miss the early layers on
one coordinate at very little cost.

Reserve the last digit as a guard, fixed to zero on every early
suffix. Partition the remaining $n-1$ sites from the right as
before. This changes $m_i$ to $\alpha_r^{\lfloor(n-1-i)/r\rfloor}$
and leaves its exponential estimate unchanged. We construct the
same terminal spectrum on $d=n-k$ sites with
$$
 \|z\|_\infty^2\le {\rm poly}(d)7^{-d},\qquad
 \max_{y:\ y_d\in\{0,\pm1\}}|z(y)|^2
 \le {\rm poly}(d)7^{-d}(5/7)^d.
$$

### Choosing the phases

Group the terminal frequencies by their first $d-1$ digits w.
Let $t=n_3(w)$, and let R be the Laurent polynomial of degrees
$-3,\dots,3$ on the unit circle interpolating
$$
 R(\zeta^j)=
 \begin{cases}1& j=0,\pm1,\pm2,\\-\rho&j=\pm3,\end{cases}
 \qquad \zeta=e^{2\pi i/7}.
$$
The coefficients are obtained by seven-point Fourier inversion.
They have modulus at most one and conjugate symmetry. Thus R
is real on the circle and $|R|\le7$ there.

For $t\ge12$ we have $7(.842)^t<1$ and $\rho<.842$.
Thus $1-(-\rho)^t R$ is positive everywhere on the circle.
By [Fejér–Riesz factorization](https://uva.theopenscholar.com/files/james-rovnyak/files/p71.pdf#page=2)
it is $|P_t|^2$ for an ordinary polynomial of degree at most
three. For one representative of each conjugate w pair set
the seven unitary coefficients at $(w,j)$ to
$$
 7^{-d/2}\zeta^{2j}P_t(\zeta^j).
$$
They have exactly the required moduli. Their inverse Fourier sum
in the guard digit is supported on $2,3,4,5$ by character
orthogonality. Set the coefficients at $(-w,-j)$ to their
conjugates. This preserves that support.

For $t<12$ use positive square roots. These exceptional groups
have total spectral mass at most
$$
 q^d+2\sum_{t=0}^{11}
 {d-1\choose t}(2/7)^t(5/7)^{d-1-t}
 \le {\rm poly}(d)(5/7)^d .
$$
Give each nonzero conjugate pair of groups a common independent
random sign. The group w equal to zero has positive DC and stays
fixed. For any physical point, Cauchy bounds the squared
contribution of each pair by $14\cdot7^{-d}$ times its spectral
mass. For the zero group replace 14 by 7. On the three bad guard
digits only exceptional groups contribute. Hoeffding with these
two variance bounds and a union bound over all points prove
both claimed estimates simultaneously, with only an $O(d)$
factor multiplying the respective mass bounds.

### Closing the cross estimate

All early draws have last digit zero. In any hard neighbor of
such a word the terminal mass per point is at most
$\mathrm{poly}(n)7^{-n}(5/7)^d$. Consequently for each $i\le k$,
$$
 T^n w_{k+1} E_{i,k+1}\le
 \mathrm{poly}(n)(3T/7)^n q^k(5/7)^{n-k}.
$$
The exponential base is $(3T/7)q^{a/2}(5/7)^{1-a/2}<.923$.
Together with the terminal self estimate this proves the stronger
claim. All cancellations at hard shifts are exact, since the
guard changes only phases of the terminal spectrum and all
early suffixes are still separated. Only the estimate on E is
asymptotic.

In particular the loss here is entirely in the nonzero frequency
slices. Even at the endpoint bias $e^{-bn/2}$ the common
amplitudes satisfy the hard zero-frequency equations exactly.
This does not imply idempotence or give an upper bound on
the unrestricted rate.

## How close the correlations are to a probability law

Write $R(s)=\langle h,h(\cdot+s)\rangle$. The total sum is M.
Its negative mass after division by M is exponentially small.
In fact let $R_0$ be the terminal contribution including weight
$q^k$. Then $R_0/M$ is an actual probability law, since
$g(0)=g(\pm1)=1$, $|g(\pm2)|,|g(\pm3)|<.7$ and only the
terminal term contains DC. On prefix-only shifts this term
equals $q^k$, so alone it fails the hard correlation conditions.
By Parseval the squared norm of the correlation of a single
unit layer is N times the sum of fourth powers of its unitary
coefficients. For layer i its maximum squared coefficient is
at most $6n/7^{n-i}$. Hence
$$
 \|R-R_0\|_2\le\sqrt{6n}\sum_{i=1}^k w_i7^{i/2}
 =O(\sqrt n (q\sqrt7)^k).
$$
Cauchy gives
$$
 \|(R-R_0)/M\|_1
 \le O(\sqrt n)(q\sqrt7)^{-(n-k)}
 =O(\sqrt n)(0.841166)^n .
$$
At shifts whose terminal part is nonhard, $R_0\ge .3q^n$.
The squared norm bound therefore limits the number of negative
entries there to $O(n)7^k q^{-2(n-k)}$. Counting all remaining
shifts costs at most $7^k3^{n-k}$. In total fewer than $4.96^n$
shifts can be negative for sufficiently large n. Any such shift
has zero guard component because each early layer is fixed there.

The small relative error does not justify replacing R by $R_0$.
That replacement would erase the entire early spectrum, which
has mass $1-q^k$ and carries the low collision cost. Exact global
nonnegativity with the same cost remains an open strengthening.

## Locating the remaining sign problem

The Gemini guard review suggested that the terminal law by itself
made every prefix-only shift safe. For a shift with nonhard
digits followed by a last change of $\pm1$, later contributions
cancel exactly. Earlier suffix correlations can have either sign.
We can enforce the missing cancellation by the following revision.

Split the common partition additionally at k. Use complete blocks
separately in the first k digits and the $d-1$ unguarded terminal
digits, padding both remainders by zeros. In the terminal blocks
restrict the product code to a common subset Y of size a power
of two, retaining at least half. Write the suffix of each early
layer as $X_i\times Y$ followed by the fixed guard. The earlier
argument about equal blocks still works, with at most two
incomplete blocks and a factor of two in the bound on collision.
Indeed in layer j the later complete prefix blocks remain uniform
and Y has identical uniform distribution throughout.

Identify Y with a binary vector space. Since $k/n\to a/2<1/2$
there are enough distinct characters to give each $x\in X_i$
its own real character $\chi_x$ on Y. At $(x,y)$ use the sign
$$
 \epsilon_x\eta_y\chi_x(y),
$$
where the two families of signs are independent and unbiased.
No homomorphism from the physical alphabet to Y is required.
For a suffix shift supported only on the prefix positions, any
distinct x and x' at that displacement give zero product sum over
y by character orthogonality. For a nonzero hard shift on the
terminal coordinates there are no pairs in Y at that displacement.
Consequently the following statements hold for R.

* If the terminal shift is hard and nonzero, every term vanishes.
* For shifts only on the prefix, let j be the last nonzero digit.
  All earlier terms vanish by orthogonality. The result is exactly
  $q^{j-1}(q+(1-q)\cos(6\pi s_j/7))\ge0$.
* As before, any change in the guard kills every early term.

The Fourier estimate now costs only one extra polynomial factor.
For a fixed character, first bound each inner sum over y by
$\sqrt{24n|Y|}$ using Hoeffding. Condition on those signs and
apply the complex sum bound again to the outer sum over x.
The result is at most $24n\sqrt{|X_i||Y|}$. The two failure
probabilities per test are at most $4e^{-6n}$, enough to union
bound even over $n7^{2n}$ choices. The exponential statements
and the bound of $4.96^n$ exceptions still apply. The maximum
squared layer coefficient is now bounded by $288n^2/7^{n-i}$.
The relative L1 prefactor becomes $O(n)$ and the first counting
prefactor becomes $O(n^2)$.

There is also a useful necessary test for a remaining negative
shift. Write its suffix displacement in layer i as $(v,t)$
with nonzero terminal part t and unchanged guard. Put
$r_Z(u)=|Z\cap(Z+u)|$. With a simultaneous choice of the signs,
a negative entry requires at least one i for which
$$
 \frac{w_i\sqrt{r_{X_i}(v)r_Y(t)}}{|X_i||Y|}
 \ge \frac{.3q^n}{200 n k}.
$$
To check this, color the directed translation edges by three
matchings in each physical group, since nonzero displacements
give subgraphs of disjoint seven-cycles. Within each pair of
matchings, the products of endpoint signs on one side are
independent unbiased signs, likewise on the other side, with
fixed coefficients of modulus one from the characters. The
same two Hoeffding bounds with real signs, each at threshold
$\sqrt{16n}$ times the coefficient norm, give the claimed
$200n$ factor after summing at most nine pairs. If $v=0$, group
the sum for each y edge over x first. In this case the
coefficient has magnitude
$|\sum_x\chi_x(y)\chi_x(y+t)|$, which need not be bounded by
$\sqrt{|X_i|}$. This case needs an additional choice of labels.

Assign the characters by a uniform random injection. At every
distinct pair of y labels the coefficient is a sample sum without
replacement from a balanced population of signs. Exposing the
sample successively gives a conditional expectation martingale
with increments bounded by two. Indeed interchanging two possible
next signs couples the remaining completions by a transposition
and changes the total by at most two. Hence the probability of
exceeding $16\sqrt{n|X_i|}$ in modulus is at most $2e^{-32n}$.
Fix labels satisfying the bounds simultaneously and use the
one-sided matching argument on Y with threshold $4\sqrt n$
times the coefficient norm. This gives at most
$192n\sqrt{|X_i|r_Y(t)}$ before normalization. For all cases the
union bounds use at most a constant times $n7^{2n}$ tests and
the weaker real-tail probability $2e^{-8n}$ still suffices.
Compare the sum of the resulting early bounds with the terminal
floor $.3q^n$ to obtain the test.

The test is useful only for nonzero terminal displacements.
Very high multiplicities can still occur, especially for shifts
supported in just one common block. An extra argument is needed
to control their signs or eliminate them by a different synthesis.

## An exact positive correlation law nearby

For this last construction let U be the subgroup of shifts
supported on the first k digits. Use
$$
 R_+=R_0+1_U(R-R_0).
$$
It agrees with R on U, where orthogonal signs give nonnegativity.
Elsewhere it is nonnegative by the terminal law. All hard
equations hold. Moreover $R-R_0$ is a sum of autocorrelations
with nonnegative weights. Multiplication by $1_U$ averages their
Fourier transforms along all terminal frequencies, preserving
positivity. This keeps the bound on the off-DC coefficients,
since each early layer has zero spectral mass on every frequency
with first k digits zero. These layers use disjoint prefix
frequencies, also disjoint from the terminal term. In particular
$R_+(0)=1$, $\sum R_+=M$ and
$\|(R-R_+)/M\|_1=O(n)(.841166)^n$.

This supplies a single nearby probability law $R_+/M$ with
all hard constraints and nonnegative spectrum. For each early
layer its suffix power spectrum has become exactly uniform
after the averaging. Indeed on prefix-only shifts that layer
has correlation zero for any nonzero suffix displacement after
digit i, and the cosine correlation otherwise. Thus the averaged
law has lost the specific signed suffix spectra. Small error
in the correlation law divided by M supplies no estimate on
the low collision energy of a square root of the new spectrum.
Finding such phases, or proving an exponential price, remains open.

## Checks and scope

The rate theorem therefore also holds if we impose both the
$4.96^n$ exceptional-shift bound and the existence of such a
positive law within normalized L1 distance $.842^n$ for all
large n. The proof uses $T=7q$ and the seven-letter overlap
structure. It gives no universality claim for other graphs.

[Reproduction](../checks/hard_phases.py) includes rational checks
on the exponents, numerical spectral factor checks, direct
small examples of the shift identities, and a four-letter
example where the initial correlation has negative entries
and the repaired law has none up to floating point tolerance.
The small examples check identities only. The rate proof uses
the displayed estimates and the factorization theorem.

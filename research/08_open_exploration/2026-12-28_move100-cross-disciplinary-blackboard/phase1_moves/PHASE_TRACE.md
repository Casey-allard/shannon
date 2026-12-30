# A congruence test for a common Fourier phase assignment

[Wave rounding](WAVE_ROUNDING.md) and B51 allow data without one Boolean
realization. [GLn review](../G259.md) pointed to a different use of the
norm. It limits the support of a possible denominator obstruction. The
following finite argument assumes no results on L-functions.

## Criterion at arbitrary length

Use $G=\mathbb F_7^n$, $N=7^n$, $\zeta=\exp(2\pi i/7)$, $\pi=\zeta-1$.
Use the **unnormalized** positive Fourier transform. For integral
$1\le M\le N$ take amplitudes $A(k)\in\mathbb Z[\zeta]$ with
$A(0)=M$ and $A(tk)=\sigma_t A(k)$ for $t\ne0$,
where $\sigma_t(\zeta)=\zeta^t$. Require Parseval mass
$\sum_k|A(k)|^2=NM$.

For $a\in\{0,\ldots,6\}^n$, write $r=\sum a_i$ and define
$$
 h(a)=\min\{j\ge1:7^{2j}M\ge\prod_i(a_i+1)\}.
$$
Let $\Delta_i$ be forward difference in frequency coordinate i.
Our additional constraints on the **same amplitudes** are rational
linear congruences
$$
 \boxed{7^{h(a)-1}\operatorname{Tr}_{\mathbb Q(\zeta)/\mathbb Q}
 \left(\pi^{-r}\Delta^a A(0)\right)\in\mathbb Z.} \tag{1}
$$
Rows with $h(a)>\lfloor r/6\rfloor$ are automatic. Indeed
$7=\prod_{t=1}^6(1-\zeta^t)$ is a unit times $\pi^6$ since each ratio
$(1-\zeta^t)/(1-\zeta)$ is integral of norm one. The trace after
multiplication by $7^{\lfloor r/6\rfloor}$ is rational, integral away
from seven and of $\pi$-valuation at least $-5$. A rational has
$\pi$-valuation a multiple of six.

**Theorem.** These hypotheses and (1) are equivalent to A being the
transform of an M-element set. To require a separated code add just
$$
 \sum_k |A(k)|^2\prod_{i=1}^n(1+2u\cos(2\pi k_i/7))=NM,\qquad
 u=1/(2\cos(\pi/7)). \tag{2}
$$

**Proof.** Let f denote the inverse transform. By covariance $Nf(x)$ is
a Galois-fixed algebraic integer, hence integral. Put
$[j]_\zeta=\sum_{b=0}^{j-1}\zeta^b$ for $0\le j\le6$. Differencing
the characters gives
$$
 T_a=\operatorname{Tr}(\pi^{-r}\Delta^a A(0))
     =\sum_x f(x) U_{a,x},\qquad
 U_{a,x}=\operatorname{Tr}\prod_i[x_i]_\zeta^{a_i}
        \equiv -x^a\pmod 7.
$$
Indeed in the cyclic polynomial product the trace is seven times
the constant coefficient minus its value at one. This proves
necessity and permits rational arithmetic throughout.

Suppose k is the least nonnegative integer with $Q=7^kf$ integral
and $k>0$. The reduction of Q modulo seven is nonzero. Choose the
lexicographically first a with $\sum_x Q(x)x^a\ne0$ modulo seven.
Such an a exists by univariate interpolation in each coordinate.
On the nonzero residue support, the monomials $x^b$ for $0\le b_i\le a_i$
are linearly independent. Pair them with $x^{a-c}$ for c in the
same box, using weights Q. When b precedes c the exponent $a+b-c$
precedes a. Reducing powers via $X^7=X$ can only decrease exponents.
The matrix is triangular with nonzero diagonal. Consequently
$$
 \prod_i(a_i+1)\le|\operatorname{supp}(Q\bmod7)|
 \le\sum_x Q(x)^2=7^{2k}M.
$$
Hence $h(a)\le k$. But $7^kT_a$ is nonzero modulo seven, which
contradicts (1). Thus f is integral. Now $\sum f^2=\sum f=M$
forces every term $f(x)(f(x)-1)$ to vanish. Finally the physical
kernel of (2) is the product of the one-site weights $1,u,u$ on
$0,1,-1$ and zero elsewhere. After division by N its diagonal
already contributes M. Every confusable distinct pair contributes
strictly positively. This proves both directions.

If marginal counts on sites I are already integral, omit every row
supported inside I. Its trace depends only on that marginal. This
includes all transversal marginals for the paired-input problem.

## A false assignment survives every proper coordinate restriction

Take a genuine code C of size M with $7\nmid M$, $M<7^{n-1}$.
Choose any v with every coordinate nonzero. Multiply $A(tv)$ by
$\zeta^t$ on that line alone. All magnitudes, pair counts and (2)
survive. Every individual linear functional still has actual
nonnegative integer counts, since its law is unchanged or cyclically
shifted. Even the entire law on every proper coordinate subset is
unchanged, by Fourier restriction.

Writing $m_j=|\{x\in C:v\cdot x=j\}|$, inversion gives the fake density
$$
 f'(x)=1_C(x)+(m_{v\cdot x-1}-m_{v\cdot x})/7^{n-1}.
$$
Some difference is nonzero as seven does not divide M. All have
magnitude below the denominator. Therefore (1) detects the change.
This works at rates approaching capacity. Take maximum codes at
increasing lengths, deleting at most one word for divisibility.
The size hypothesis eventually holds by the Lovász upper bound.

There is an explicit detecting row. Use $a=(1,6,\ldots,6)$.
In the difference sum only $t=v_1^{-1}$ can contribute a change.
All relevant binomial coefficients are units modulo seven. Since
$A(tv)\equiv M\bmod\pi$ and $(\zeta^t-1)/\pi$ is a unit, multiplication
of the trace change by $7^{n-1}$ gives the trace of an integral
element nonzero modulo $\pi$. Its trace is nonzero modulo seven
because all six Galois conjugates have the same residue. The
denominator is exactly $7^{n-1}$, while $h(a)\le n-1$ for $n\ge2$.

The test has exponentially many rows and still needs a joint choice
of phases. It does not give a bound on feasible M. The fake phases
even have exactly the magnitudes of a true code. A converse must
exclude **every** common assignment for an inadmissible magnitude
profile. A positive route can instead construct one assignment
meeting (1) and (2).

[Replay](../checks/gln_transfer.py)

## Reducing the phase choice to ideals

At the limiting rate it suffices to consider $7\nmid M$ (delete at
most one word). Translate so the vector sum of the codewords is zero.
This fixes translation uniquely. Now **every nonzero frequency has
nonzero amplitude** since its reduction modulo $\pi$ is M.

Choose one representative v per projective line. At fixed magnitudes
on the line and fixed mass M, each principal ideal $(A(v))$ allows
**at most one** centered histogram of $v\cdot x$. Indeed if two
amplitudes generate the same ideal their ratio is a unit in
$\mathbb Z[\zeta]$ with absolute value one at every embedding.
Write it as $\sum_{j=0}^6 b_j\zeta^j$ with integer coefficients.
Parseval on seven points gives
$$
 \sum_{i<j}(b_i-b_j)^2=7\sum_j b_j^2-(\sum_j b_j)^2=6.
$$
A nonconstant integer tuple has at least six unequal pairs, with
equality only for a singleton against six equal entries. Hence the
ratio is $\pm\zeta^s$. Reducing modulo $\pi$ rules out the minus
sign. Multiplication by $\zeta^s$ translates the histogram (the
amplitude and total determine it by the six conjugates). Its first
moment changes by $sM$, forcing $s=0$.

Thus a fixed candidate pair spectrum has a finite reconstruction
procedure. On each line enumerate the centered nonnegative integer
histograms of mass M with the prescribed cyclic autocorrelation.
Distinct choices give distinct ideals dividing $(A(v)\overline{A(v)})$.
Impose (1) on the resulting line choices. For a spectrum with the
correct Parseval mass and energy, any surviving assignment constructs
a separated code by inversion. This uses no ideal factorization
algorithm. Enumeration may be large.

Distinct centered codes of the same size and spectrum must disagree
in ideal on at least $N/(12M)$ lines. Their indicator difference g
has support at most $2M$. Cauchy gives
$\|\widehat g\|_\infty^2\le2M\|g\|_2^2$, so Parseval needs at least
$N/(2M)$ frequencies, six per changed line. This separates distinct
solutions exponentially but does not ensure existence.

## A centered test with the same pair data at capacity rate

Even centering leaves genuine choices. Use the nine-word homometric
pair in [Cycle 2](../../../05_exact_theta_stages/stage26_theta_c7/dual/CYCLE2_MIXED_CUBIC.md#an-exact-homometric-pair).
Center both codes U and V. Of 57 projective lines, 35 have different
histograms, including 26 of full support. On $(1,1,1)$ the two lists are
$$
 (2,2,0,3,1,0,1),\qquad (1,0,3,2,0,2,1).
$$
Their difference has its first nonzero moment modulo seven at degree
three. Consequently the amplitude difference has $\pi$-valuation
exactly three. Expand $(1+\pi)^j$ and use that $\binom j3$ has
leading coefficient $1/6$ and the lower coefficients vanish modulo seven.

Take any centered code B of size prime to seven on $n-3$ sites,
possibly the zero-length singleton. Start with $U\times B$, and on
the all-ones line alone use the amplitudes of $V\times B$. The
entire spectrum of squared magnitudes, proper coordinate marginals,
centering and every separate line test survive. Yet the assignment
fails (1) at $a=(1,2,6,\ldots,6)$. Only the all-ones frequency
changes inside this difference box and its coefficient is a unit.
The amplitude difference still has valuation three since the B
factor is a unit at $\pi$. Now $r=6(n-2)+3$. As above the trace
change has denominator exactly $7^{n-2}$ and $h(a)\le n-2$.
Taking B at rates approaching capacity gives the same phenomenon
at those rates. The product with B costs only three fixed sites.

This is a test of gluing individual choices. Both globally consistent
assignments exist in the example. Ruling out a candidate spectrum
requires controlling the choices jointly.

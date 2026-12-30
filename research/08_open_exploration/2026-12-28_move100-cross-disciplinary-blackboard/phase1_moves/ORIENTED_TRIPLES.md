# Opposite orientations with identical pair data

[Ambient](AMBIENT.md) and [G213](../G213.md#review) remove any need
to scan a segment of pair types to test equality. Here the changed
premise is that the **same edge** needs third words for two
incompatible joint types. A Fourier coefficient invisible to every
pair introduces exact zeros in opposite directions.

## One-letter law

Write $u=1/(2\cos(\pi/7))$, $V=(1,u,0,0,0,0,u)$,
$w=1+2u$, $T=7/w$. For $(x,y,z)$ modulo seven put
$$
 F_+=\tfrac T3(V(x-y)+V(y-z)+V(z-x))+
 \lambda\sum_{j\in(x,y,z)}\sin(2\pi(x+y+z-3j)/7),
\quad
 \lambda=\frac{T}{3(2\sin(4\pi/7)-\sin(8\pi/7))}.
$$
Count repetitions. Negate the sine term for $F_-$. Both functions
are symmetric under permutations of the three arguments and
invariant under simultaneous translation. Reflection interchanges
them. The laws $\pi_\pm=F_\pm/343$ are nonnegative with each
singleton uniform and the **same** ordered pair law
$$
 \rho(x,y)=(2+T V(x-y))/147 .
$$
This is the [physical kernel](EDGE_TAIL.md) displacement law
at $s=1/3$, with uniform origin. Both laws vanish on triples
with three separated pairs. At difference two they impose
$$
 \pi_+(z\mid x,x+2)=V(z-x)/w,\qquad
 \pi_-(z\mid x,x+2)=V(z-x-2)/w.
$$
For example (0,0,2) has positive mass only in the first law,
and (0,2,2) only in the second. The possible third letters
over (0,2) intersect only at 1. All conditional single-letter
probabilities given zero, one or two of the other letters
are at most $1/w$. The [integer checker](../checks/chiral_triangle.py)
verifies these facts over the cubic field after dividing the
sines by $\sin(2\pi/7)$. It finds 238 positive ordered triples
per orientation. Decimal entropy values below are numerical.

## A trilinear inequality for real codes

For any separated code C of M words,
$$
 \sum_{x,y,z\in C}\prod_i F_\pm(x_i,y_i,z_i)
 \le (M T^n)^{3/2}. \tag{1}
$$
Write $b_j=(1+2u\cos(2\pi j/7))/w$ for frequencies
$0,\pm1,\pm2$. The other two vanish. The features
$\sqrt{b_j}\exp(2\pi i jx/7)$ have Gram $T V$. After
dividing Fourier coefficients by the corresponding three
square roots the absolute tensor A has these nonzero entries
and their permutations:
$$
 (0,0,0):1,\qquad (j,-j,0):1/3\ (j\ne0),\qquad
 \pm(1,1,-2):k=\lambda/(2b_1\sqrt{b_2})<1/2 .
$$
The checker verifies the last inequality by squaring.

Its trilinear norm is one. A symmetric nonnegative
tensor attains its norm on equal nonnegative unit vectors.
Take absolute values and among maximizing triples maximize the
norm of their sum. Fix one vector and call the resulting symmetric
matrix B. The other two satisfy $Bv=Lu, Bu=Lv$ for norm L
by equality in Cauchy (here u,v denote the two vectors).
Replacing both by the normalized sum preserves the objective
and strictly increases the norm of the total sum unless equal.
On a common unit vector with constant coordinate a and norms
b,c on the two nonzero frequency pairs, the form is at most
$$
 a^3+a(b^2+c^2)+3kb^2c
 \le a+(2k/\sqrt3)(1-a^2)^{3/2}\le1,
$$
using $\max(1+a)\sqrt{1-a^2}=3\sqrt3/4$.

For arbitrary arrays X,Y,Z with first-index slices $X_i,Y_j,Z_l$,
the triangle inequality and induction give
$$
 |A^{\otimes n}(X,Y,Z)|\le
 \sum_{ijl} A_{ijl}\|X_i\|\|Y_j\|\|Z_l\|
 \le\|X\|\|Y\|\|Z\|.
$$
The second step uses the one-site norm on the three vectors of
slice norms. No factorization of the arrays is assumed. This also
bounds the complex tensor by taking absolute values before summing.
Finally the sum of word feature tensors has squared norm $MT^n$
by separation. Inserting three copies proves (1).

## An exact combinatorial target

Take lengths n divisible by 42. Round the positive entries
of $n\pi_+$ down, respecting translations and permutations.
Distribute the remaining count uniformly over the seven
constant triples. This works since each orbit size is a
multiple of seven. Reflect to get the negative table.
Errors are bounded independently of n. Both tables have
the same pair margins by translation and exchange symmetry.
No zero receives mass. Write
$$
 D=H(\rho)-\log7-\log w\simeq1.11836,\quad
 E=H(\pi_+)-H(\rho)-\log w\simeq0.77319 .
$$

**Equivalence.** Theta equality is equivalent to existence
along growing lengths of nonempty separated codes on n sites
plus $o(n)$ tag sites satisfying the following on their n-site
parts, counting occurrences.

* Every word has at least $\exp(nD-o(n))$ neighbors of the
  prescribed ordered pair table.
* Every such pair has at least $\exp(nE-o(n))$ completions
  to **each** prescribed triple table in the same code.

The error bounds are uniform. Even just average ordered triple
degree $\exp(n(D+E)-o(n))$ or higher for one sign suffices for the
reverse implication. In fact separate the M occurrences into
L classes by tags, $\log L=o(n)$. The norm of the sum in (1)
is at most $\sqrt{LMT^n}$ by the triangle inequality and
Cauchy on class sizes. Each target tuple contributes
$\exp(n(3\log7-H(\pi_+))+O(1))$ to the left side. Thus the
degree condition gives $M T^{2n}e^{-o(n)}\le(LMT^n)^{3/2}$,
forcing $M\ge T^n e^{-o(n)}$. This uses no presumed size.

### Making all completions simultaneous

Assume theta equality. Take a near-rate block code of length d
with B words, d a multiple of 42 tending to infinity. Use
$d$ blocks so $n=d^2$. At each internal node independently
translate the next block code. Every tree is separated with
$B^d$ leaves and each string has inclusion probability
$B^d/7^n$. Put $\mu=B^d/T^n=e^{-o(n)}$.

Request all exact singleton, pair and triple extensions above,
with the other zero, one or two length-n strings **arbitrary**
provided they have the required marginal counts. Each request
specifies an ordinary conditional type class S. Use its product
conditional probabilities from the unrounded law, multiplying
each row by w. These weights lie in $[0,1]$ and sum to w.
Every member of S has the same product weight l. Its total
weight $l|S|$ is $w^n$ times at least an inverse polynomial:
within each of finitely many context groups the prescribed counts
are within bounded error of expectation on the positive support,
so apply multinomial Stirling bounds. Thus the weighted number
X of satisfying leaves has mean $\mu$ times at least an inverse
polynomial and at most $\mu$.

By the [causal tree moment estimate](CAUSAL.md#a-finite-estimate),
$\mathbb E X^p\le[p(d+1)T^d]^p$: X is bounded above by
the unrestricted weighted sum. This bound also follows by
exposing p paths in order, grouping each new path by its longest
old prefix, paying at most $T^d$ at the split and at most one
in expectation at each subsequent fresh block. With $p=n^2$,
clipping at $U=2p(d+1)T^d$ loses at most $U2^{-p}$ in expectation
and occurs with probability at most $2^{-p}$ per request.

Take $L=\lceil U n^5/\nu\rceil$ independent trees, with $\nu$
the minimum of the unclipped means. Thus $\log L=o(n)$.
For each request apply multiplicative Chernoff to clipped
variables divided by U, with relative error $1/n$. Failure
probability is $\exp(-\Omega(n^3))$. A union bound over
$O(7^{2n})$ requests and all clipping events succeeds.
Attach distinct binary tags in letters 0 and 2 to separate
the trees. Dividing by l, the resulting count for **every**
request is
$$
 (1+o(1)) L B^d |S|/7^n .
$$
Retain only occurrences of uniform singleton type. All pair
and triple requests already force this type. The singleton
request guarantees nonemptiness. The two claimed exponents
follow by conditional type counting. The construction assumes
theta equality only in the forward implication.

### Scope

This does not infer a contradiction from incompatible single-site
supports. Different completions may realize the two signs. It
shows exactly how much simultaneous branching must be possible.
The saturation argument extends to any fixed finite family of
bounded conditional laws with the indicated rounding property,
including pentagon controls with their own w, without asserting
that the heptagon sine formula transfers. Neither a fixed-order
moment relaxation nor a product ansatz for the original code
is used. A uniform exponential degree loss would prove strictness.

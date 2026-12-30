# Separately exact common sums with uniformly small phase changes

[Seed volume](SEED_VOLUME.md) showed that the tracial pair row passes
the bias cap. We retain unit modulus and the exact shifted equations,
unlike the disk relaxation of [G247](../G247.md). The missing condition
is multiplication of the **same** phases across every pair.

Write $N=7^n$, $q=T^n$, $M=\lfloor q/2\rfloor$, and use the off-diagonal
p of [Tracial](TRACIAL.md#a-probability-row-and-an-exact-triangle).
Put $R=(\delta_0+(M-1)p)/M$. With unnormalized transform let
$A_j=M\sqrt{\widehat R(j)}$. Thus $A_0=M$ and
$1/2\le A_j^2/M\le 2$ off zero by $|\widehat p(j)|\le1/(q-1)$.
These magnitudes beat every proposed bias cap at theta root size.

There exist $F_j$ of these magnitudes with $F_0=M$ and Hermitian
symmetry, and symmetric products $B_{jl}$ of magnitudes $A_jA_l$,
conjugating under negation, such that
$$
 \sum_j B_{j,k-j}\chi_d(j)=N F_k\mathbf1_{d=0}
 \quad(d\in\{-1,0,1\}^n),\qquad
 B_{jl}=F_j F_l e^{i\epsilon_{jl}},\quad
 \max|\epsilon_{jl}|\le .81^n
$$
for all sufficiently large n. Pairs containing zero, opposite pairs
and equal pairs need no correction. This is **not** a code. It tests
the precision required for a phase consistency argument.

## Construction

Use independent uniform fourth roots as phases on representatives of
nonzero sign pairs, conjugated on negatives. For sum zero the equations
hold by R. For each nonzero k write $z_j=F_jF_{k-j}/M$.
Let P be the orthogonal Fourier projection onto the displacement cube,
with counting norms. We want the projection of the corrected z to be
the constant $F_k/M$. Its kernel is the product of
$(1+2\cos(2\pi t/7))/7$ and its infinity norm is $L^n$, $L<1.459$.

Separate out j=0,k. Their projected contribution has 2-norm at most
$2\sqrt{2M}(3/7)^{n/2}$. The remaining projected sum is uniformly
$O(n(3/7)^{n/2})$ in infinity norm with high probability for all k.
Indeed each summand has mean zero, including the square at k/2.
Changing a sign-pair variable affects at most four terms. The sum
of squared bounded differences for a projected entry is at most
a constant times the squared row norm $(3/7)^n$ by Cauchy-Schwarz.
Apply bounded differences to real and imaginary parts and union bound.
The target constant is smaller at exponential scale.

## Right inverse on each suffix

Choose a prefix of $h=\lceil 4\log n\rceil$ coordinates leaving
a nonzero suffix K of k. Exclude suffixes $0,K,K/2$. On any other
suffix y the phases of z across the prefix are independent uniform
fourth roots: the two suffixes y and K-y are distinct, nonzero and
not opposite. Hence the derivative $i z_j$ is real or imaginary with
equal probability independently on this slice.

For either color, projection of vectors supported on that color onto
the prefix cube has a right inverse of 2-norm at most 2 simultaneously
on every such slice, with high probability. Indeed if U has orthonormal
columns for this real Fourier subspace, the color-restricted Gram has
expectation I/2 and independent row contributions of operator norm
$(3/7)^h$. [Tropp, Matrix Chernoff, Corollary 5.2](https://arxiv.org/pdf/1004.4389)
bounds failure of a 1/4 lower eigenvalue by
$3^h\exp(-c(7/3)^h)$, sufficient over all k and slices.
The inverse infinity norm is at most $2\sqrt{7^h}$ by norm comparison.

First lift a desired cube function to one vanishing on the three
excluded suffixes with the same suffix projection. For suffix
projection Q and excluded-set mask E, use
$(I-E)(I-QE)^{-1}$ on the range of Q. Both 2 and infinity norms
are bounded by 2 eventually because
$\|QE\|_2\le\sqrt{3(3/7)^{n-h}}$ and
$\|QE\|_\infty\le3(3/7)^{n-h}$. This preserves prefix bandwidth.
Then apply the prefix inverses separately for real and imaginary parts
and divide by the signed derivative magnitudes (at least 1/2).
Average the real angle lift with its reflection $j\mapsto k-j$,
which commutes with P and preserves z and the exclusions.
This gives a real right inverse J of $t\mapsto P(izt)$ on symmetric
cube functions with polynomial bounds in both norms.

## Two error scales

Use the norm on bandlimited residuals given by the infimum over
bandlimited decompositions $w=u+v$ of
$$
 \|u\|_\infty/.66^n+\|v\|_2/1.21^n .
$$
Take both pieces symmetric by averaging. The initial residual
$w_0=F_k/M-Pz$ has norm o(1) by the two estimates above, since
$\sqrt{3T/7}<1.21$. On the unit ball write $Jw=x+y$ by lifting
the two pieces. Then $\|x\|_\infty\le\mathrm{poly}(n).66^n$,
$\|y\|_2\le\mathrm{poly}(n)1.21^n$ and
$\|y\|_\infty\le\mathrm{poly}(n)(1.21\sqrt{3/7})^n$
by point evaluation **before** lifting. Both lifts vanish on excluded
suffixes, so z is bounded by 2 wherever angles change.

For $H(t)=e^{it}-1-it$, the map
$w\mapsto w_0-P(zH(Jw))$ takes the ball into itself. Indeed the
part $P(zH(x))$ costs at most $\mathrm{poly}(n)(.66 L)^n$ in
the first scale. The remainder costs at most
$\mathrm{poly}(n)(.66^n+(1.21\sqrt{3/7})^n)$ in the second by
$|H(x+y)-H(x)|\le |y|(|x|+|y|)$ and 2-norm contraction.
Brouwer gives a fixed point. Its angles are bounded by $.81^n$
eventually. Choose corrections for one representative of each
nonzero sum pair and conjugate for its negative. This proves the claim.

The prefix and norm constants have slack. The proof uses no assertion
that theta is attainable. It does not apply unchanged to the pentagon
where the two-scale estimates differ. Exact rank one remains necessary
for a code. A test accepting entrywise phase errors of this size in
otherwise exact common sums cannot give the midpoint ceiling.

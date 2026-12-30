# An exponential contact test directly on physical codes

[Local energy](LOCAL_ENERGY.md) gives a test at the physical
endpoint. To try to force it, replace V at all sites by
$K_s=(1-s)B+sV$. Its energy on an ordinary code C of size M
lies between $M^2/T^n$ and M by PSD order. Thus at theta rate
the normalized weighted pair law has denominator $Me^{-o(n)}$.
The following calculation needs real nonnegative input weights,
beyond positivity of Fourier coefficients. Unlike a general
tensor claim for copositive comparisons, both residual kernels
used here have nonnegative Gram factors.

Take $s=1/10$ and $L=(1-s)B+sI$. Then
$$
 K_{2s}-L=s(I+2uA-B)
$$
where A is the heptagon adjacency matrix. On nonnegative vectors
x of sum one the quadratic form of $I+A$ is at least $1/3$:
move the mass of adjacent occupied vertices to one endpoint
without increasing the form (it is affine in that split),
then use the independence number three. Since $2u>1$, the
displayed difference costs at least $s(1/3-1/T)$.
The entries of $K_{2s}$ are at most $0.8/T+0.2$.
Consequently $0.993K_{2s}-L$ is copositive, using
$3.317<T<3.318$.

The residual L has a nonnegative Gram factorization by inspection.
For $K_v$, normalize by multiplying by T. Its translation kernel
has constant coefficient one and cosine coefficients
$d_j=2v(1+2u\cos(2\pi j/7))/(1+2u)$ for $j=1,2,3$.
They are nonnegative with sum $v(T-1)$. Each kernel
$1+\tfrac12\cos(2\pi j(x-y)/7)$ is the average outer product
of $1+\cos(2\pi j(x-z)/7)$ over uniform z. Thus $K_v$ has
nonnegative Gram factors for $v=0.1,0.2$ since $2v(T-1)<1$.

Telescoping gives for every nonnegative vector a and prescribed
window J of size j
$$
 \langle a,(L^{\otimes J}\otimes K_s^{\otimes J^c})a\rangle
 \le 0.993^j\langle a,V^{\otimes n}a\rangle .
$$
Indeed replace each L by $0.993K_{2s}$. For each outer product
of nonnegative factors on the remaining sites, the contracted
input on the replaced site is nonnegative. Finish by PSD order.

Take the uniform indicator of C. The left side is the original
$K_s$ pairing weighted by $r^{N_J}$ where $N_J$ counts strict
adjacencies in J and $r=(0.9/T)/(0.9/T+0.1u)>0.82$.
Thus under the $K_s$ pair law
$$
 \Pr(N_J\le0.03j)\le (T^n/M)(0.993/0.82^{0.03})^j .
$$
The base is strictly below one. This forces an exponential tail
on every prescribed linear window for theta-rate physical codes.

## Where it stops

The upper comparison also holds on the pentagon at the level
of the argument with adjusted constants (its independence number
is two). It is compatible with equality. It does not bound the
unrestricted rate yet. At $s=1$ the weighted pair law of a code
is entirely diagonal, so a bound uniform up to that endpoint
would prove strictness. The residual Gram method cannot just be
continued there. In any nonnegative Gram decomposition of V each
column is supported on a clique of size at most two, forcing
total row sum at most twice the trace by Cauchy, whereas the
actual sum is $7(1+2u)>14$. Even a positive tail exponent for
each fixed $s<1$ could shrink to zero. This identifies the
uniformity issue before doing any parameter optimization.

## A fixed-kernel alternative to taking the endpoint limit

The particular tail estimate cannot have a uniform exponential
base below one all the way to $s=1$ for every code. Even a
singleton contributes $(s+(1-s)/T)^n$ in diagonal weight.
Instead keep $s=1/10$ fixed. Define
$$
 R_n=\max_C\lambda_{\max}
        (K_s^{\otimes n}[C,C])
$$
on physical separated codes. Then
$$
 \Theta=T\quad\Longleftrightarrow\quad
 \sup_n R_n^{1/n}=1 .
$$
Indeed $A_n/T^n\le R_n\le1$ by PSD order. Conversely choose
a unit eigenvector on a maximizing code, nonnegative by entrywise
positivity. For this single class E is one. In the subset law
q of [Local energy](LOCAL_ENERGY.md) the eigenvalue is
$\sum_S q(S)s^{|S|}$. For $0<\delta<1/2$,
$$
 R_n\le (A_n/T^n)\exp(n[h_2(\delta)+\delta\log(T-1)])
        +s^{\delta n}.
$$
This follows by the same entry bound on small subsets and
probability normalization on the rest. Tensor repetition permits
arbitrarily large lengths in the supremum. Thus root one forces
theta attainment by taking $\delta$ down to zero. Quantitatively,
if $r=\sup_n R_n^{1/n}$ then
$\Theta/T\le r\le\max\{(\Theta/T)e^{h_2(\delta)+\delta\log(T-1)},
s^\delta\}$ by supermultiplicativity of the finite maxima.

This asks for exponential contraction on **every separated support**
of one explicit strictly positive, completely positive kernel.
The kernel itself need never approach V. It differs from a product
test on one prescribed trial vector. Its maximizing vector may be
arbitrarily correlated. The low-adjacency part already contracts
exponentially by the above proof, which works for every nonnegative
unit vector on a code. The remaining matrix keeps only pairs
with more than $0.03n$ strict adjacent positions. An exponential
upper bound on its largest eigenvalue uniformly over codes would
suffice, and the small-subset estimate proves necessity under
strictness as well. The singleton obstruction has disappeared.
This reduction still uses the full independent-support condition.

## Restriction to a single segment of pair types

A stronger reduction keeps all circular distances. In the following
$K=K_{1/10}$, $K(d)=K(0,d)$, $c=\cos(\pi/7)$ and
$C_j(d)=\cos(2\pi jd/7)$. For an ordered pair let P be the
empirical displacement distribution after averaging with its
reflection. Consider the segment
$$
 P_a(d)=\frac T7 K(d)(1+a C_3(d)),\qquad 0\le a\le 1/(2c^2).
$$
For every fixed positive tolerance, retain in each principal
matrix only pairs whose P lies within that tolerance in total
variation of this segment. Then the limsup nth root of the
maximal retained eigenvalue is one **iff** physical theta equality
holds. In fact under equality the uniform indicator on near-rate
codes already suffices. Throughout, “retained eigenvalue” means
the largest eigenvalue of the entrywise truncated symmetric
matrix. Such truncation need not preserve PSD.

### Proof

Write $m_j(P)=\sum_d P(d) C_j(d)/K(d)$, with $C_0=1$.
For any nonnegative unit vector on a code use the unnormalized
pair weights given by its two components times the K product.
Their total is at most one. Exponentially little weight can have
either $|m_1|$ or $|m_2|$ above any fixed positive threshold.
Indeed $K\pm t C_j$ lies between zero and V in PSD order for
small t, since the two corresponding Fourier eigenvalues lie
strictly between zero and those of V. Its tensor pairing is
therefore at most one. On a pair of the indicated sign the
log ratio per letter is at least $t|m_j|-O(t^2)$, uniformly
by positivity of K. Choose t small after the threshold.

For every fixed $b>1/(4c^2)$, exponentially little weight can
have $m_3-bm_0$ above a fixed positive threshold. Use
$L_t=K+t(C_3-bJ)$. This matrix has a nonnegative Gram
factorization for small positive t by the cosine construction
above, with strict slack in the constant budget at zero.
Also $K_{1/5}-L_t$ is copositive for sufficiently small t.
Indeed the base difference $W/10$ is PSD. On its nullspace
inside the probability simplex the first two Fourier modes
vanish, so every vector is of the form
$$
 x_j=(1+r\cos(6\pi j/7-\phi))/7,\qquad 0\le r\le1/c.
$$
The bound follows from the closest phase to the negative axis.
Hence $x^\top C_3 x=r^2/4<b$. In a neighborhood of this
compact zero set the perturbation has the right sign.
On the remaining compact set the base difference has a
positive minimum. Telescoping through nonnegative Gram factors
bounds the tensor pairing of $L_t$ by one. The same log ratio
argument proves the claimed upper tail.

There is a distinction for the other sign. The full weighted
mean of $m_3$ is nonnegative because each summand replacing
one K by $C_3$ is PSD. This gives **no exponential lower-tail
claim**. Instead a fraction at least $\epsilon/(D+\epsilon)$
of the weight has $m_3\ge-\epsilon$, where $D=1/\min_d K(d)$.
If total weight is $e^{-o(n)}$, removing the previous exponential
tails leaves $e^{-o(n)}$ mass for fixed tolerances. This applies
to normalized indicators of theta-rate codes by the constant
component bound.

Letting tolerances shrink and b decrease to $1/(4c^2)$ gives
exactly the segment by compactness: the even vector $P/K$ has
no first or second mode, its constant is $T/7$ by normalization
and the zero third mode of K, and its relative cosine coefficient
is $2m_3/m_0$. Conversely the truncated matrix is nonnegative
and dominated entrywise by the full one, so root one implies
equality by the fixed-kernel bound.

In particular the segment requires strict adjacency fraction
at least $2TK(1)(1-1/(2c))/7>0.137$, and a positive fraction
of separators as well. For a strict upper bound it suffices
to control this neighborhood at **one** fixed tolerance.
Neither PSD order nor the one-site copositive perturbation
bounds the retained part strictly. The argument gives no
full-law concentration at the lower endpoint.

## Shrinking the segment with the physical row bound

The segment proof works unchanged at any fixed $0<s\le1/10$,
using $K_s$ in P and in the matrix, and $K_{1/5}$ as comparator.
In fact at $s\le1/100$ it suffices to keep
$$
 0\le a\le\min(1/(2c^2),40s).
$$
Here it is essential that the rows run over independent sets.
Write $H=TV-1$ entrywise, so $D=TK_s=1+sH$. With U uniform
on the seven displacements, $\mathbb E_U H=\mathbb E_U HC_3=0$
and $\mathbb E_U H^2=T^2(1+2u^2)/7-1<1.6$.
Thus $\mathbb E_{P_a}\log D\le 2s^2$, by Taylor's bound
$(1+x)\log(1+x)\le x+0.6x^2$ on $|x|\le0.03$.
Also $\mathbb E_{P_a} C_3=a\mathbb E_U D C_3^2\ge0.48a$.

To price this last mode deform the row Gram itself. Set F to
zero except on the edges $(j,j+1)$ and their reverses, where
it is $\cos(6\pi(j+1/2)/7)$. It has operator norm at most two
and zero compression to the nullspace of V: it shifts frequencies
by $\pm3$, while the null frequencies are $\pm3$ with differences
$0,\pm1$. The positive eigenvalues of V exceed 0.74. Thus for
$0<e\le0.01$,
$$
 G=(V+eF+6e^2 I)/(1+6e^2)
$$
is PSD by the Schur complement since $4/(0.74-0.02)<6$.
Its diagonal is one and its zeros still separate. Use the unit
handle along the sum of its seven vectors. With $l=7/T$,
$z=2\cos(3\pi/7)$, their squared overlaps are
$$
 p_j=\frac{(l+6e^2+ez C_3(j))^2}
 {7(l+6e^2)(1+6e^2)}.
$$
For $a\ge0$ this gives
$\mathbb E_{P_a}\log(Tp_j)\ge0.19ae-6.2e^2$.
Indeed the constant term is at least $-6e^2$, and for
$r=z/(l+6e^2)$ one has $0.20<r<0.22$.
Use $\log(1+x)\ge x-x^2$ for $|x|<0.01$ on $er C_3$.

Taking $e=s/2$, this beats $2s^2$ strictly at $a\ge40s$.
By continuity the same strict comparison holds in a neighborhood
of that compact portion. For each center translate every other
codeword by its negative. The products of the p values over the
translated code sum to at most one by Bessel. Consequently the
K row sum on the excluded types is exponentially small, uniformly
in the center. The row bound controls the symmetric operator
norm. Together with the segment result this proves the reduction
for the shortened segment, using arbitrarily small fixed
neighborhoods to discard the rest. No statement uses a varying s
as n grows. At $s=0$ the kernel is constant and has no such
frequency test.

### A barrier at the center of the remaining question

At $P_0$ the log comparison is impossible, even for a fixed
block of any length k with independent $P_0$ displacements.
For any unit vectors orthogonal on separated block words and
any unit handle let p be the squared overlaps. Their sum is
at most $(7/T)^k$: tensor those vectors with the complementary
[singleton vectors](../G211.md#proof) to obtain an orthonormal
family and apply Bessel. Since $P_0^{\otimes k}$ is proportional
to the product kernel values, Jensen gives
$$
 \mathbb E_{P_0^{\otimes k}}
 \log(p/K_s^{\otimes k})
 \le \log\frac{\sum p}{(7/T)^k}\le0 .
$$
Here kernels are evaluated on displacements and zero overlap
means log minus infinity. This applies to the expected log test,
not to a code-dependent choice of which rows or blocks to use.
A new upper argument needs compatibility between different
rows, a non-product condition on the displacement law, or a
different test. The cosine-segment restriction alone is not
a proof of a gap.

# From conditional matrices to a genuine code

[Flat extension in the earlier review](../../../06_socratic_steps/socratic_step23_convocation/algebraic_geometer/README.md)
asks for zero rank jump of a moment matrix. [G207](../G207.md#review)
shows that at every attainable rate one can arrange exact zero
Schur residual. We give a quantitative sufficient condition that
permits nonzero residual, does not need a fourth completion, and
outputs a separated code. Unlike bucket 51 we use the action of
all conditional matrices on a common space. Unlike the pinching
bounds in bucket 13 we count actual surviving messages.

## Sequential sampling theorem

On any finite simple graph choose arbitrary finite-dimensional
Hermitian effects $0\le E_x\le I$ indexed by vertices. Let $\tau$
be normalized trace and $\|X\|_2^2=\tau(X^*X)$. Set
$$
 A_x=\sin(\pi E_x/2),\quad B_x=\cos(\pi E_x/2),\quad F_x=A_x^2,
 \qquad W=\sum_x\tau(F_x^2).
$$
Choose an order. Define
$$
 D=\sum_{x<y}\left(\|[E_x,E_y]\|_2^2+
 {\bf1}_{x\sim y}\|E_x E_y\|_2^2\right).
$$
Here adjacency means distinct confusable words for Shannon codes.
For every $0\le p\le1$,
$$
 \alpha\ge p W-16p^2 D .
 \tag{1}
$$
In particular for $W>0$, $\alpha\ge W^2/(W+64D)$ by maximizing
at $p=\min(1,W/(32D))$ for positive D and taking $p=1$ otherwise.
All constants are independent of dimension
and graph.

Start with matrix I as the density in normalized trace. Sample
each vertex independently with probability p. At selected x
branch a density Z into $A_x Z A_x$ for yes and $B_x Z B_x$ for
no, using their traces as the unnormalized probabilities. The
sum preserves trace and preserves I. Keep each yes with no later
adjacent yes. The output is independent since an adjacent pair
of yes outcomes deletes its earlier member.

Fix the sampled set. For any chosen x, summing over earlier
histories leaves I. The yes branch leaves $F_x$. The probability
of keeping x is $\tau(T_m\cdots T_1 F_x)$ where later sampled y
give the maps
$$
 T_y Z=B_y Z B_y+{\bf1}_{x\not\sim y} A_y Z A_y .
$$
These are positivity preserving and positive contractions as
operators on Hilbert–Schmidt space. In fact the full map has
eigenvalues $\cos(\pi(\lambda_i-\lambda_j)/2)$ on matrix units
in a basis diagonalizing $E_y$. The shortened map has eigenvalues
$\cos(\pi\lambda_i/2)\cos(\pi\lambda_j/2)$.
Since $F_x\le I$, the probability is at least
$\langle F_x,T_m\cdots T_1 F_x\rangle$.

Here is the needed product estimate, inspired by the
[quantum union bound](https://www.cs.cmu.edu/~odonnell/papers/quantum-union-bound.pdf).
For positive Hilbert space contractions let $v_0=v$,
$v_i=T_i v_{i-1}$ and $d=\|v\|^2-\Re\langle v,v_m\rangle$.
Then
$$
 d^2\le\left(\sum_i\langle v,(I-T_i)v\rangle\right)
       \left(\sum_i\langle v_{i-1},(I-T_i)v_{i-1}\rangle\right)
 \le 2d\sum_i\langle v,(I-T_i)v\rangle .
$$
Indeed telescope the inner product and apply Cauchy–Schwarz.
The second factor is bounded by the squared norm loss since
$T_i^2\le T_i$, and that loss is at most $2d$.

For a nonneighbor, $1-\cos t\le t^2/2$ in the displayed basis
bounds the single loss by $\pi^2\|[E_y,F_x]\|_2^2/8$.
The scalar function defining F is $\pi/2$-Lipschitz, so
diagonalizing $E_x$ bounds this by
$\pi^4\|[E_y,E_x]\|_2^2/32$. For a neighbor use
$1-\cos a\cos b\le(a^2+b^2)/2$ directly. The loss is at most
$\pi^2\|E_y F_x\|_2^2/4\le \pi^4\|E_y E_x\|_2^2/16$.
Here $F_x\le(\pi/2)E_x$ by Lipschitz continuity and both commute.
Twice either coefficient is below 16. Summing the resulting
bounds and averaging over sampled sets proves (1).

For projections and zero edge products the loss takes the simpler
form $pW-2p^2\sum_{x<y}\|[E_x,E_y]\|_2^2$, since pinching removes
exactly the off-diagonal blocks and neighbors cost zero. In
particular commutation gives the full W. A classical independent
set on any graph, including the pentagon and Haemers controls,
gives W equal to its size with scalar indicators and D zero.

## Test from third moments alone

Take the space H of singles, including the constant via fixed
size. Define the effect by the conditional form
$$
 \langle f,E_x g\rangle=\mathcal E[\bar f X_x g],\qquad f,g\in H .
$$
It suffices for the given triples to make this form positive
and dominated by the singles Gram. This guarantees descent to
the quotient and $0\le E_x\le I$. If the size equations hold
then $\sum_x E_x=kI$. Thus $W\le(\pi/2)^2 k$. If along unbounded
lengths $k=T^{n-o(n)}$, $W\ge k e^{-o(n)}$ and
$D\le k e^{o(n)}$, (1) proves $\Theta(C_7)=T$. More generally
the same conditions transfer any root rate. These are sufficient
conditions, and the rate is preserved in the converse construction:
by [G207](../G207.md#review), after deleting at most one word
the translation orbit of a code spans every character by singles.
The effects are then multiplication by the actual indicators, so
$W=k$ and $D=0$. This converse does not assume theta attainment.

For a fourth completion there is a useful certificate. Let
$U_x:H\to H_{\le2}$ map a linear form f to $X_x f$ and let
$R_x$ be its component perpendicular to H. These are well-defined
because $\|U_x f\|^2=\langle f,E_x f\rangle\le\|f\|^2$.
The repeated and crossed entries give
$$
 U_x^*U_y=E_x E_y+R_x^* R_y=U_y^*U_x,\qquad
 R_x^*R_x=E_x-E_x^2 .
$$
The first operator vanishes at an edge. Consequently for
$J=\sum_x R_xR_x^*$ and $d=\dim H$,
$$
 D\le 3\operatorname{Tr}(J^2)/d,\qquad
 \operatorname{Tr}J/d=k-\sum_x\tau(E_x^2).
$$
Indeed the commutator is a difference of two adjoint error terms.
Their squared norms sum over ordered pairs to
$\operatorname{Tr}(J^2)/d$, and edge products equal the errors
up to sign. It suffices, for example, that
$\sum_x\tau(E_x^2)\ge k e^{-o(n)}$ and $\|J\|\le e^{o(n)}$:
$F_x\ge E_x^2$ and scalar Jensen on the eigenvalues weighted by
the eigenvalues themselves gives
$W\ge\sum_x\tau(E_x^4)\ge(\sum_x\tau(E_x^2))^3/k^2$.
This allows a nonzero rank jump. In particular a rank count for
the Schur residual by itself does not price a loss of rate.

## Decision on the two current laws

For the clipped triples the conditional covariance of the bits
has counting-matrix norm $O(k/N)$ by [Row dilation](ROW_DILATION.md).
For the cycle triples the same estimate follows by applying the
triple term bound of [Cycle extension](CYCLE_EXTENSION.md#all-centered-pair-squares)
to a function with one nonzero H-centered row, then minimizing over
the centering constant. In detail, with $p_0=k/N$, the averaged
squared row test bound is $O(k^2)\|f\|_2^2$. For a row supported
at x this is $O(p_0^2)\sum_y |f(x,y)|^2$. Divide by the pin
probability $p_0$ and use that subtracting the H mean costs
bounded norm. Values on x and forbidden neighbors are fixed in
the conditional covariance.

The singles Gram in counting coordinates is $M=p_0 L$ with
$L\succeq cI$ in both cases by [the linear estimates](DISPLACEMENT.md#two-estimates-on-the-lower-moments).
The matrix of the conditional form there is
$p_0(m_x m_x^*+C_x)$ for conditional mean and covariance of the
whole bit vector. Conjugating by $M^{-1/2}$ gives a rank-one
matrix plus an operator of norm $O(p_0)$. The largest eigenvalue
is one since $E_x X_x=X_x$, and $d=N$. Thus for **both** laws
$$
 1\le W\le 1+O(Np_0^4)=1+o(1),
 \qquad T^4/7^3<1.
$$
Even a perfect fourth completion would not increase this W.
The two laws are useful tests for the upper relaxation but poor
inputs to this constructive theorem. The construction question
now concerns triples with a large high-eigenvalue component and
small total interaction cost, without imposing the diffuse
conditional spectra of either law.

## A single harmonic projection and an exact finite objective

Use $G=(\mathbb Z/7)^n$, $N=7^n$, $B=\{0,\pm1\}^n$.
On frequencies let $D_h$ have diagonal $\chi_a(h)=\exp(2\pi i a\cdot h/7)$.
For any orthogonal projection P of rank r put $P_h=D_hPD_h^*$.
Use **ordinary trace** in
$$
 C=N\sum_{a,b,c\in G}|P_{ab}P_{bc}-P_{a,a+c-b}P_{a+c-b,c}|^2,\qquad
 H=\sum_{h\in B\setminus\{0\}}\operatorname{Tr}((P P_h)^2).
$$
Then
$$
 \alpha(C_7^{\boxtimes n})\ge pr-p^2(C+H),\qquad
 \alpha(C_7^{\boxtimes n})=\max_P(r-C-H).
$$
Indeed use $E_x=P_x$ above. The full pinching loss on $P_x$
is $\|[P_x,P_y]\|_2^2$. For an edge add
$\tau((P_x P_y)^2)$, the squared norm of $P_yP_xP_y$.
The factor two in the product estimate turns the unordered
sum into an ordered one. Translation then cancels the normalized
trace denominator. In entry ac of $[P,P_h]$ each product through
b has multiplier $\chi_{b-c}(h)-\chi_{a-b}(h)$. Parseval gives
exactly C. Conversely project onto the Fourier images of the
point vectors of a code. Translates commute and forbidden
translates are orthogonal. This attains equality at p=1.

Thus along growing lengths $r=T^{n+o(n)}$ and $C+H\le r e^{o(n)}$
would prove theta attainment by taking $p=r/(r+2C+2H)$.
The converse follows from codes. This still requires a construction
or a universal estimate. For fixed P put
$U=\sum_h\operatorname{Tr}(PP_h)=N\sum_a P_{aa}^2$ and
$V=\sum_h\operatorname{Tr}((PP_h)^2)$. Expanding the commutator
gives $C=2(U-V)$ and $U\ge V\ge r$. For the m-fold tensor power
$$
 C_m=2(U^m-V^m),\qquad H_m=(r+H)^m-r^m
$$
by trace factorization. Any strictly positive cost for a fixed
nonzero block therefore grows exponentially relative to rank.

## What a higher harmonic recovers

Take the seven equatorial points at angles $2\pi j/7$ on the
unit sphere in three dimensions. Every homogeneous polynomial
f of degree l in x,y has homogeneous harmonic extension
$$
 \sum_{s=0}^{\lfloor l/2\rfloor}
 \frac{(-1)^s z^{2s}}{(2s)!}(\partial_x^2+\partial_y^2)^s f .
$$
The Laplacian cancels term by term. Taking
$f=(x+iy)^a(x-iy)^{l-a}$ yields equatorial frequency $2a-l$.
At degree six these seven residues cover every mode exactly once.
Degree seven covers them with zero duplicated. Thus the full
degree-six measurements of an arbitrary weight vector on these
points recover **every** lower moment by linear combination.
Degree five cannot do this for arbitrary weights, since the
restriction has dimension at most six. A single seventh overtone
is constant. For the complementary indicator all nonconstant
Fourier coefficients simply change sign.

Tensoring complete local bases preserves all information about
a noiseless word distribution. For a received symbol compatible
with either 0 or 1, all its harmonic features still agree across
those two possible origins. This is why the objective above
charges forbidden shifts even for complete harmonic data.
The same reasoning works on the pentagon at degree four.

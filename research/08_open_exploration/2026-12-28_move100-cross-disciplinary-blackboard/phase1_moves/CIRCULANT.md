# No scalar circulant rank 19 at the fourth power, over any field

[G90](../G90.md) proposed a specific way to falsify the [complementary rank test](DOMINATION.md) over a field. A rank-19 fit of $\overline{C_7^4}$ would imply $D_h(C_7)\ge7/19^{1/4}>T$ for that field's fractional Haemers $h$. The familiar one-axis estimate $2^3(7/3)$ still allows 19. Instead of treating the seven translated subspaces only by their dimensions, follow the same vectors through three shifts and compress a coordinate projector.

**Theorem.** Write $G=C_7$, $m\ge4$, $d=2^{m-1}$. If a scalar matrix over any field has
$$
 M_{x,y}=F(x-y),\qquad F(0)=1,\qquad
 F(a)=0\quad(0\ne a\in\{0,1,-1\}^m)
$$
on $\mathbb Z_7^m$, then
$$
 r=\operatorname{rank} M\ \ge\ \left\lceil\frac{35d+7}{15}\right\rceil .
$$
In particular $r\ge20$ when $m=4$. We allow asymmetric fits and impose no positivity.

## The common shift argument

In the group algebra with commuting generators $Z_i$ of order seven, set $L(Z^a)=F(a)$. Quotient by the radical of the bilinear pairing $L(uv)$, an ideal by associativity. The resulting algebra $R$ has dimension $r$ since in the monomial and inverse monomial bases the matrix of the pairing is $M$. The functional descends by pairing with the unit.

Write $Z=Z_1$ and $B=\{0\}\times\{0,1\}^{m-1}$. The $d$ monomials indexed by $B$ span a space $U$ with projection
$$
 P v=\sum_{b\in B} Z^b L(Z^{-b}v).
$$
Indeed these vectors and functionals pair to the identity by the ternary moments. Also $PZ^{\pm1}U=0$. In particular $r\ge2d$.

Both $U$ and $Z^2 U$ lie in the kernel of $PZ^{-1}$, of dimension $r-d$. Thus requiring $Z^2 v\in U$ on $v\in U$ costs at most $r-2d$ dimensions. On that subspace requiring the same of $Z^2 v$ costs at most another $r-2d$. Therefore
$$
 W=\{v\in U:Z^2v,Z^4v\in U\},\qquad w=\dim W\ge5d-2r .
$$
For $v\in W$ the seven projections $P Z^j v$ equal $Z^j v$ for $j=0,2,4$ and vanish for $j=1,3,5,6$ by the adjacent shifts.

It suffices to show $r\ge7(w+1)$ when $w\ge2$. If $w\le1$ then $r\ge(5d-1)/2\ge(35d+7)/15$ for $d\ge8$.

## Characteristic different from seven

Extend scalars to a splitting field without changing rank. Evaluation identifies the group algebra with functions on tuples of seventh roots by the invertible Fourier matrix. Write $L$ as a weighted sum of evaluations. Quotienting retains exactly those tuples $s$ with nonzero weight $p_s$. The projection matrix on them is
$$
 P_{s,t}=p_t\prod_{i=2}^m(1+s_i/t_i).
$$
Let $E_a=7^{-1}\sum_{j=0}^6 a^{-j}Z^j$ select tuples with first root $a$. For $v\in W$,
$$
 PE_a v=\tfrac17(1+a^{-2}Z^2+a^{-4}Z^4)v.
$$
Hence $E_a$ is injective on $W$. If $E_a v=0$ the multiplier kills $v$, yet at all roots other than $a$ it is nonzero since a nonidentity seventh root cannot have sixth power one. This includes characteristic three.

Each fiber therefore has at least $w$ elements. At equality $E_a W$ fills that fiber and applying $E_a$ to the formula forces the principal block of $P$ to be $(3/7)I$. In odd characteristic every off-diagonal entry is nonzero, impossible for $w\ge2$. In characteristic two its diagonal entries are $d p_s=0$ whereas $3/7=1$. Thus each fiber has at least $w+1$ elements.

## Characteristic seven

Here put $N=1+Z+\cdots+Z^6=(Z-1)^6$. Since $(Z-1)^7=0$, the rank of $N$ counts size-seven nilpotent Jordan blocks and is at most $r/7$. But
$$
 PNv=(1+Z^2+Z^4)v\quad(v\in W)
$$
and the multiplier is a unit, being three plus a nilpotent. Thus $\dim NR\ge w$.

If equality held, $NW=NR$ and $NP$ would act on this ideal as $3I$, since $NZ^j=N$. Choose nonzero $s\in NR$ killed by all $Z_i-1$, taking successive kernels of commuting nilpotents. Then $Rs$ is one-dimensional. Yet
$$
 3s=NPs=L(s)N\prod_{i=2}^m(1+Z_i).
$$
Here $L(s)\ne0$ by the equation and every factor is a unit, being two plus a nilpotent. Thus $s$ generates $NR$, contradicting $w\ge2$. This proves $r\ge7(w+1)$ also in this characteristic. Substitution of $w\ge5d-2r$ finishes the proof.

## Scope

Independent review checked the shift argument and the characteristic-seven quotient, caught the characteristic-two exception to off-diagonal nonvanishing and supplied the diagonal repair. This is a written proof. It excludes neither arbitrary scalar fits nor block fits. Averaging translations can increase rank. The lower bound has root two asymptotically, below $7/T$. For the pentagon the three continuations used here do not fit around the cycle. Nothing assumes linearity of independent codes, complement saturation at a spectral point, or theta equality on Haemers graphs.

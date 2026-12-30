# Two flat phases give exact simultaneous prices

[Clifford phases](CLIFFORD_PHASE.md) paid a factor of 16 per word.
Changing to a complex frame gives the exact independence number at
**every length** and a product rule for the vector version. The
remaining optimization over correlated arrays is open.

Put $T=7/(1+2u)$, $u=1/(2\cos(\pi/7))$, $s=1/\sqrt T$.
At length n use $K=(I+uA)^{\otimes n}$ for cycle adjacency A,
$B=K\circ K$ (entrywise square) and C for closed confusability.

## A scalar tensor representation

The initial numerical search required one orbit of a phase to
fit the entire spectrum. Mix two orbits instead, preserving the
same mean and modulus in both. Put
$$
 Y=1-s-X,\quad U=X^2+4sY,\quad V=Y^2+4X(1-X).
$$
Choose a root of $UV-X^2(2s+Y)^2=0$ in each of
$(-.060,-.059)$ and $(.427,.428)$. Endpoint signs are
$-,+,+,-$ and U,V are positive in both intervals. Set
$$
 a+d=X,\quad b+c=Y,\quad a-d=\sqrt U,\quad
 b-c=-X(2s+Y)/\sqrt U .
$$
For $F(t)=\sum_{j=0}^6 w_j e^{2\pi ijt/7}$ take real coefficients
$w=(s,a,b,0,0,c,d)$. Then $ad=-sY$, $bc=-X(1-X)$ and
$ab+cd=-sX$. Thus the three cyclic autocorrelations at nonzero
distances vanish, the last being $ac+bd+bc=0$. Since $F(0)=1$,
$|F(t)|=1$ for all seven inputs.

Choose t uniformly modulo seven and e uniformly in $\{-1,1\}$.
Use $f_i=F(t+ei)$. The mean is s and the averaged Gram has Fourier
weight $(X^2+2sY)/2$ at each of the frequencies $\pm1$. These
weights exceed .28 and fall below .11 respectively. Mix the roots
to give weight $(1+2u\cos(2\pi/7))/7\in(.24,.25)$ there.
The first root has probability between .70 and .80. The constant
weight is $s^2$, the third pair vanishes and the second pair is
forced by the unit diagonal. These are the Fourier weights of
$I+uA$. Tensor independently across sites. For the resulting
$28^n$ outcomes with probabilities P,
$$
 |f_x|=1,\qquad E f_x=s^n,\qquad E\bar f_x f_y=K_{xy}.
$$

[Exact interval checks](../checks/flat_frame.py) use the unique roots
in $(1/2,1)$ of $u^3-2u^2-u+1=0$ and $8c^3+4c^2-4c-1=0$
for $u$ and $\cos(2\pi/7)$ respectively (by the cyclotomic sum
and monotonicity). The floating reconstruction is an extra control.
Run from the campaign directory with assertions enabled.

~~~sh
python3 -I -B checks/flat_frame.py
~~~

## A product rule

For nonnegative demand d define $\Gamma(d)$ to be the least
$\rho$ for which a complex vector function z satisfies
$\|z(\omega)\|^2\le\rho$ everywhere and
$\|E\bar f_x z\|^2\ge d_x$ for all x. Set $v_x(\omega)=P(\omega)f_x(\omega)$.
The primal uses a Hermitian PSD Gram Z with diagonal at most $\rho$
and $v_x^*Zv_x\ge d_x$ (take $Z_{\omega\eta}=\sum_j z_j(\omega)
\overline{z_j(\eta)}$). Its dual is
$$
 \max_{h,y\ge0} h\cdot d,\qquad
 \sum_\omega y_\omega=1,\quad
 \sum_x h_x v_xv_x^*\preceq\operatorname{diag}y .
$$
These are the multipliers of the two families of constraints.
Large positive multiples of the identity with larger diagonal cap
give strict feasibility. Every such h bounds the weighted sum of
squared correlations by one on pointwise unit vector functions.

The gauge is monotone and subadditive. Tensor primal functions
and tensor dual witnesses to get **exactly**
$\Gamma(d\otimes d')=\Gamma(d)\Gamma(d')$. In the latter step
both sides of each matrix inequality are PSD. This is the
[SDP product principle](https://arxiv.org/abs/0803.4206) applied
directly. It only asserts equality for product demands.

## Recovering the finite optimum

For $q>0$ put $r_x=q_x/(Cq)_x$. The clock construction of
[Clifford phases](CLIFFORD_PHASE.md) gives
$\sum r_x\le A_n=\alpha(C_7^{\boxtimes n})$.
For all nonnegative p,
$$
 \max_{S\text{ separated}}\sum_{x\in S}(Bp)_x
 \le \Gamma(Bp)\le\sum_x p_x.
$$
Bessel gives the lower bound by $h=1_S$, $y=P$. For the upper
bound take the vector with entries $\sqrt{p_y}f_y$. In particular
$\Gamma(Bp)$ is the full mass for separated support.
Approach the indicator of a maximum code by positive q, so r
approaches one on that code. This proves
$$
 \sup_{q>0}\Gamma(Br)=A_n .
$$
In the scalar mixed test of G269, with this new complex frame,
take $z=f_y$ with probability $r_y/\sum r$. Its response is
exactly $T^n Br/\sum r$. The same maximum-code Bessel bound
therefore gives $D_n=T^n/A_n$ without rounding. Both versions
give the same finite optimum. This does not supply an algorithm
for the outer optimization.

# Uniform exponent improvement for every product test

The [square certificates](EXPONENT.md) allow correlated tests on codes that split into independent blocks. Here **the code is arbitrary**. The restriction is on the test. B79 leaves the physical cost of changing the observation channel open. A seven-vector inequality retains orthogonality across adjacent first-letter sections even when both are occupied. It yields a common representation of all seven letters for each pair of test values.

Put $p=2/(1+10^{-9})$. For every $D$, every code $E$ and every nonnegative product $a(y)=\prod_i a_i(y_i)$,
$$
 \sum_{x\in E}(Wa(x))^p\le \sum_y s^{D-|y|}a(y)^p,\qquad
 s=T-1,\quad T=7/(1+2u).
 \tag{1}
$$
Here $p$ is an exponent. The report probability in the reference law is $1/T$. All pivots are arbitrary and fixed. The small decrement is for transparent estimates. Independent review checked the stability argument and suggested the Fourier estimates.

## Adjacent orthogonality

Let $z_0,\ldots,z_6$ be real vectors in any common Hilbert space, with $z_i\perp z_{i+1}$ cyclically. For nonnegative $a_0,a_1$ we prove
$$
 \left\|\sum_i\big((1-w_i)a_0+w_i a_1\big)^{p/2}z_i\right\|^2
 \le (s a_0^p+a_1^p)\sum_i\|z_i\|^2,
 \qquad (w_0,\ldots,w_6)=(1,u,0,0,0,0,u).
 \tag{2}
$$
To see why this suffices let $f$ be the vector of coefficients on the left divided by $\sqrt{s a_0^p+a_1^p}$, ignoring the trivial zero test. Then there is a symmetric matrix $G$ with diagonal one and entries zero on separated pairs, satisfying $G\succeq ff^\top$. Indeed the cone obtained by projecting positive semidefinite matrices onto the diagonal and separated entries is closed. Bounded diagonals bound every entry by Cauchy–Schwarz. If the specified entries of $I-ff^\top$ are outside that cone, separation gives a positive semidefinite matrix $Z$ supported on those entries with $\mathrm{tr}(Z)<f^\top Z f$. Its Gram vectors contradict (2).

Tensor the resulting matrices across sites. On any code the product restricts to the identity, and it dominates the outer product of the tensor of the $f$'s. Its restricted squared vector norm is at most one, proving (1). There is no assumption that the code itself factors.

## Distance to equality for the linear coefficients

Write $v_i$ for the [original unit vectors](PIVOT.md), with Gram $P=I+u\,\mathrm{Adj}(C_7)$, and $h$ for their unit handle. For $t\ge0$ put
$$
 H=\sqrt T h+(t-1)v_0,\quad S=\sum_i v_i\otimes z_i,\quad
 S=H\otimes m+R,\qquad R\perp H\otimes\mathcal H .
$$
Here $\mathcal H$ is the space of the $z_i$. Then $\|H\|^2=s+t^2$ and $\|S\|^2=\sum\|z_i\|^2$ by adjacency. Contraction by $H$ gives the exact identity
$$
 (s+t^2)\sum_i\|z_i\|^2-
 \left\|\sum_i(1-w_i+w_i t)z_i\right\|^2=(s+t^2)\|R\|^2 .
$$
We claim that for $Z^2=\sum_{i=1}^6\|z_i\|^2$,
$$
 \frac{|t-1|}{1+t} Z\le 8000\|R\| . \tag{3}
$$
The path norm excludes the forced letter deliberately.

Set $\lambda=1/(1+2u)$, $\theta_i=6\pi i/7$. Since $\sqrt T h=\lambda\sum v_i$ and the kernel of $P$ consists of the two frequency-three modes, write
$$
 z_i=d_i+\mathbf1_{i=0}(t-1)m+e_i,\qquad
 d_i=\lambda m+\cos\theta_i\,b+\sin\theta_i\,d.
$$
Project the errors onto the complement of the kernel by choosing $b,d$ accordingly. Thus $A^2=\sum\|e_i\|^2\le4\|R\|^2$ by the positive eigenvalues of $P$, all larger than $1/4$. Write $M=\|m\|$, $B^2=\|b\|^2+\|d\|^2$ and $D_i=\langle d_i,d_{i+1}\rangle$. On the five path edges, orthogonality gives
$$
 L=\sum_{i=1}^5|D_i|\le (3M+5B+A)A
$$
by Cauchy–Schwarz, since $\|d_i\|\le .5M+B$.

As a function of the index, $D_i$ has frequencies $0,\pm3,\pm1$ only. The equation at missing frequency 2 determines the two omitted real samples $D_0,D_6$. Its real determinant has modulus $\sin(4\pi/7)>1/2$, so each sample has modulus at most $2L$. All Fourier coefficients with normalization $1/7$ thus have modulus at most $L$. The constant and frequency-three coefficients are respectively
$$
 \lambda^2 M^2-\tfrac12\cos(\pi/7)B^2,\qquad
 \lambda\cos(3\pi/7)e^{3\pi\mathrm i/7}
 (\langle m,b\rangle-\mathrm i\langle m,d\rangle).
$$
Use $\cos(\pi/7)>.9$, $.47<\lambda<.5$, $\cos(3\pi/7)>.2$. Consequently
$$
 .45 B^2\le .25 M^2+L,\quad B\le2M+14A,\quad
 L\le(13M+71A)A,\quad |\langle m,d_1\rangle-\lambda M^2|\le12L.
$$
The second bound follows by substituting $2M+14A$ in the quadratic using the original upper estimate for $L$ and noting it increases on the left after moving all terms there.

Now $z_0\perp z_1$. Expanding their inner product, including the spike at zero, gives
$$
 .47|t-1|M^2
 \le 2L+12|t-1|L+(M+2B+|t-1|M+A)A
 \le (1+t)[14L+(6M+29A)A].
$$
With $x=|t-1|/(1+t)$ this implies $xM\le450 A$. For $M\le450A$ this is immediate. Otherwise divide by $(1+t)M$ and use $A/M<1/450$. Finally $Z\le\sqrt6(.5M+B)+A\le7.5M+36A$, giving (3).

## Raising the two endpoint coefficients

By homogeneity and continuity take $a_0=1$, $a_1=t^q$, $q=2/p$. The forced and silent coefficients in (2) already match the linear identity. On the two endpoints the coefficient increases from $\ell=1-u+ut$ to $(1-u+ut^q)^{1/q}$. Interpolating the first and second moments by Hölder, the increase is at most
$$
 \ell\left[\left(1+\frac{u(1-u)(t-1)^2}{\ell^2}\right)^{(q-1)/q}-1\right]
 \le .57(q-1)\frac{(t-1)^2}{1+t}
$$
since $\ell\ge .44(1+t)$. The change is along $z_1+z_6$, orthogonal to $z_0$. Both path sums have norm at most $\sqrt6(1+t)Z$. The squared norm increase is therefore at most $4(q-1)(t-1)^2 Z^2$. By (3) the available slack is at least $(t-1)^2Z^2/(2\cdot8000^2)$ since $s>1$. This proves (2) and (1).

The missing frequency is specific to this calculation on seven letters. On five letters the midpoint modes cover the entire Fourier basis. Neither this comparison nor the exponent is asserted for the pentagon or the other calibration graphs. The [correlated case](REPORT_COST.md) requires a separate argument.

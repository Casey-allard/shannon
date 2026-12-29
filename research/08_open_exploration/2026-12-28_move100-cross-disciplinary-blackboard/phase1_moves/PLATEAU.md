# B142 · A hole despite uniform coset estimates

[Coset bounds](POOL_TAIL.md) · [Projection checks](../checks/pool_tail.py)

We test whether the numerical estimates of B141 suffice for a pointwise lower bound. Keep the actual disjoint signed $22$ triples $H$ on $m=3r$ boards. Replace the core $F$ by a general nonnegative weight of nonnegative Fourier transform with $F(0)=1$ and $F\le K^{\otimes m}$. We do **not** assume it factors as the contributions of the remaining rows. The replacement below has linear minimum board support away from zero, $A=\sum F\sim 5T^r$, $Z\to7$, and satisfies (1) of B141. Yet for some frequency
$$
 \lambda(\xi)=\widehat{F(\cdot)L^{\otimes r}(H\cdot)}(\xi)\longrightarrow .6 .
$$
Every positive subtraction there can only lower the result. The example is a counterexample to an inference about kernels, not a B131 wiring or a bound on code size.

## One-dimensional calculation

Let $p=1_{\{0,\pm1,\pm2\}}$ on the seven frequencies and $a_j=7^{-1}\sum_x p(x)\omega^{-jx}$. Set $b_j=|a_j|$ and $Q(x)=\sum b_j\omega^{jx}$. Then $a_0=5/7$, and $a_j=-2\cos(6\pi j/7)/7$ for $j\ne0$. The checker gives $Q>0$, $\max Q<1.72$, $\max_{j\ne0} b_j<.258$. Convolution with the probability $W/T$ maps **both** $p$ and $Q$ to
$$
 R(x)=(5+2\cos(2\pi x/7))/7
$$
because it retains only the modes $0,\pm1$ with multipliers $1,u,u$ and $u a_1=1/7$. In particular $R(0)=1$ is its unique maximum.

## Build a positive kernel on the output variables

Use $s=(3,\ldots,3)$ and write $p_r,Q_r,R_r$ for tensor powers. Consider the spectrum
$$
 \Phi(x)=1+Q_r(x)-.4[p_r(x-s)+p_r(x+s)]+5T^r1_{x=0}.
$$
It is at least $.2$. Its inverse transform (with normalized sum) is
$$
 f(v)=1_{v=0}+\prod_i b_{v_i}-.8\cos(2\pi s\cdot v/7)\prod_i a_{v_i}
 +5(T/7)^r ,
$$
so $f\ge0$ everywhere. Replace all entries of weight at most $.01r$ by $1_{v=0}$, obtaining $f'$. The total absolute change is exponentially small by the ball size bound and $b_j\le5/7$. Thus $\widehat{f'}=\Phi+O(e^{-\Omega(r)})$ uniformly and remains positive for large $r$.

We have $\sum f'=\Phi(0)+O(e^{-\Omega(r)})\sim5T^r$. After multiplying $f'$ by $L^{\otimes r}$ the spectrum becomes
$$
 1+R_r(x)-.4[R_r(x-s)+R_r(x+s)]+5W^{\otimes r}(x)+O(e^{-\Omega(r)}).
$$
At $x=0$ this tends to seven. At $x=s$ it tends to $.6$ since $W(3)=0$ and $R(3),R(6)<1$.

## Embed into the original boards

Independently choose one of the three boards of each row uniformly. Embed $v_i$ on the chosen board as $(0,\pm v_i/2)$ with sign set by the incidence, setting other boards to zero. Each resulting linear embedding $E$ has $HE=I$. Let $F$ be the average of the pushforwards of $f'$. It is nonnegative with nonnegative spectrum by composition with $E^\top$, has $F(0)=1$, and its projection under $H$ is $f'$. Hence at $\xi=H^\top x$ the preceding formula holds exactly up to the stated error.

At a nonzero point supported on $l$ chosen boards its value is $3^{-l}f'(v)$. Every nonzero vertical board has $K(0,y)\ge u^3$. Since
$$
 f'(v)\le1.8(.258)^l(5/7)^{r-l}+5(T/7)^r,\quad
 \max(.258,T/7)<3u^3<1 ,
$$
the value is at most $u^{3l}$ for all sufficiently large $r$, uniformly for $l>.01r$. This proves the pointwise board envelope.

## Check the two small-support estimates

All nonzero terms have both board support and output support greater than $.01r$. For the convolution, projection gives $f'*f'/A$, with maximum bounded by $\sum(f')^2/A$. The bound $\sum b_j^2=5/7$ by Parseval and the squared spike contribution $25(T^2/7)^r$ give
$$
 \sum(f')^2/A=O(T^{-r}+(T/7)^r).
$$
Summing over the ball of radius $.01r$ preserves exponential decay, with exponent greater than $.005m$ by the checker. Thus the conclusions (1), (2) and (5) of B141 hold even at the earlier cutoff exponent $.005$ for this pool. Nevertheless the lower tail contains the displayed point. A proof for the real network needs information beyond the envelope, positivity and these projection bounds.

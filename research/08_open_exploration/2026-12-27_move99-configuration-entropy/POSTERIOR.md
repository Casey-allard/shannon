# Leave one coordinate out

[Fixed-order greedy](ORDER.md) can follow an exceptional list sequence. Instead use independent uniform lists and omit one position. This gives an exact test for strictness with no choice of order.

Let $q\ge5$ be odd and $C$ a nonempty code in $C_q^{\boxtimes n}$. Fix any prior $\pi$ on $C$ **before** drawing lists. Use either adjacent pairs or all unordered pairs as the list alphabet, uniformly. Take $\rho,F_q$ from [RADIUS](RADIUS.md) and put
$$
 0<z<1,\qquad b=\frac{2+(q-2)z}q,\quad
 p=\frac{(q-2)z}{qb},\quad c=\frac{z}{(1-z)b}.
$$
Sample a uniform coordinate $i$ and independent uniform lists $L_j$. Give $x$ weight $\pi(x)z^{m_{-i}(x,L)}$ where misses are counted **outside** $i$. Normalize and let $a$ be the resulting probability of $x_i\in L_i$. Define
$$
 t=\frac{z+(1-z)a}{b},\qquad E_z(C,\pi)=\mathbb E[(t-1)^2/t].
$$
Lists are sampled externally, without codeword bias. Then
$$
 \boxed{\inf_{n,C,\pi} E_z(C,\pi)=\frac{(\rho-p)_+}{c}.}\tag{1}
$$
Restricting to uniform priors gives the same infimum. Every finite code has strictly positive discrepancy. This is a written argument with independent audit.

**Line form.** Write $f(L)=\sum_x\pi(x)z^{m(x,L)}$. On a line where only $L_i$ varies, let $A,H$ denote the arithmetic and harmonic means of $f$. Then $t=f/A$, so averaging $(t-1)^2/t$ on that line gives $A/H-1$. For adjacent lists these are seven-point lines in the query torus. This formulation keeps one common positive array for all axes.

## Proof

Draw $X$ using all the lists with probability proportional to $\pi(x)z^{m(x,L)}$. Its unconditional law need not be $\pi$. Put $g=\mathbb E[m(X,L)]/n$. The conditional probability of a miss at $i$ is $z(1-a)/(bt)$. Using $\mathbb E(t\mid i,L_{-i})=1$ gives
$$
 g=\frac z{1-z}\mathbb E\left[\frac1{bt}-1\right]=p+cE_z(C,\pi). \tag{2}
$$

Each letter belongs to $2K/q$ of the $K$ possible single-site lists. Given $X$, encode each list by its miss bit and its index among lists of that kind. Subadditivity and concavity give $H(L\mid X)\le n(\log(2K/q)+F_q(g))$. Thus
$$
 0\le H(X\mid L)\le n(\log\Theta(C_q)-\log(q/2)+F_q(g))
 =n(F_q(g)-F_q(\rho)). \tag{3}
$$
Here $H(X)\le\log |C|\le n\log\Theta$. Hence $g\ge\rho$ (automatic beyond the increasing branch). Together with (2) this gives the lower bound.

For the reverse take $\rho<s<1-2/q$ and codes with the simultaneous counts of RADIUS. With uniform prior put $Z(L)=\sum_{x\in C}z^{m(x,L)}$ and $\lambda=-\log z$. Then
$$
 n^{-1}H(X\mid L)=n^{-1}\mathbb E\log Z(L)+\lambda g
 \ge F_q(s)-F_q(\rho)+\lambda(g-s)-o(1).
$$
Comparing with (3) gives $D(g\Vert p)\le D(s\Vert p)+o(1)$ for binary relative entropy. Choose $s$ approaching $\max(p,\rho)$ from above and take dimensions large enough for each $s$. Since $g\ge\max(p,\rho)$ and divergence increases strictly above $p$, this proves (1).

If $E_z=0$, every adjacent pair has probability $2/q$ for each $i,L_{-i}$. Consecutive sums determine the uniform law on an odd cycle. Extend $\pi$ by zero to the full alphabet. Its slices at $i$ then agree after applying the tensor of
$$
 A_{r,x}=z+(1-z)\mathbf 1_{\{x=r\text{ or }x=r+1\}}
$$
on the other axes. This matrix is invertible. The constant eigenvalue is $qb$ and the others are $(1-z)(1+\omega^k)$ up to orientation for a primitive $q$th root $\omega$. The original slices agree, impossible because any positive entry would give adjacent positive words. This gives no uniform margin. For the pentagon at $p=\rho_5$, (1) gives zero infimum despite strict positivity on every finite code.

## Numerical target

Let $r_T$ solve $F_7(r_T)=\log(7/(2T))$ on the increasing branch for $T=\vartheta(C_7)$. At $z_T=2r_T/(5(1-r_T))$ any dimension-independent positive lower bound on $E_{z_T}$ gives strictness. Conversely codes with $E_{z_T}\to0$ prove equality. At $z=1/310$, positive infimum gives the stronger $3.316262$ upper target.

A rational version avoids the implicit noise parameter. At $z=1/313$ we have $p=5/631<r_T$, so
$$
 \Theta(C_7)=\tfrac72\exp[-F_7(5/631+c\inf E_{1/313})].
$$
A sufficient uniform threshold is $E_{1/313}\ge0.000205$. The [exact checks](checks/posterior.py) verify this implication, the finite identity and B90 margins. No such uniform estimate has been established.

## Why the average over coordinates matters

There is no positive bound for an axis chosen in advance, even at near-capacity rates. In fact let any $k=o(n)$ axes be designated. Use $d=o(n)$ helper axes with $d\to\infty$ and $k=o(d)$, and any maximum code on the remaining positions. For the helper word use every member $u$ of $\{0,2,4\}^d$ once, appending $f(u)\in\mathbb Z_7^k$ on the designated axes. Take the product with the remaining code. This is independent by the helpers and the remaining code alone. The root rate tends to capacity.

For any helper lists, normalized weights $w_u$ using only those lists factor and satisfy $\max w_u\le(1+2z)^{-d}$. Choose labels $f(u)$ independently and uniformly. For each label $v$, the total weight sent to it has mean $7^{-k}$. By Hoeffding the probability of relative error above $1/d$ is at most
$$
 2\exp[-2d^{-2}7^{-2k}(1+2z)^d].
$$
Indeed $\sum w_u^2\le\max w_u$. A union bound over $21^d 7^k$ tests tends to zero. Fix such a labeling. Applying any list weights on the other designated sites and normalizing changes the ratios to the corresponding product law by factors between $(1-1/d)/(1+1/d)$ and its reciprocal. Every designated letter left out is consequently close to uniform **for every list realization**. The same construction works for linear $k$ with $2k\log 7<d\log(1+2z)$ by a fixed linear margin, now without the rate guarantee.

Here the hidden axes never have to separate words. A simultaneous bound must use that some axes actually perform the separation. At each axis, the two adjacent original slices have disjoint supports and their union is a code. The outstanding estimate must exploit this across axes. Inverting the smoothing matrix at one site has exponentially poor conditioning on the others.

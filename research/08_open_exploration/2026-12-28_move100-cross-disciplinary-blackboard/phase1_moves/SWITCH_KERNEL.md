# Switching a harmonic correction on a tree of actual codes

[Matrix Face](MATRIX_FACE.md) lets the final amplitude vary but preselects the operator library. [G157](../G157.md) corrects zeros for a single pair of notes. Here we construct a positive face law explicitly, so it passes **every** scalar test, including tests chosen after the code. The signed correction is adjusted during the word. A single fixed product correction cannot achieve the two estimates below at the same exponential rate.

Let $c=\Theta(C_7)$, $T=\vartheta(C_7)$ and $A=\sqrt{5c}$. For length $n$ tending to infinity there exist separated codes $C$ of size $M=c^{n+o(n)}$ and laws $p\in\mathcal F_n$ with
$$
 \min_{x\in C}p(x)\ge A^{-n}e^{-o(n)}.
 \tag{1}
$$
In particular the [minimum normalized divergence at the actual rate](KEY_INFORMATION.md) satisfies
$$
 \log(T/c)\le b_*\le \tfrac12\log(5/c)<0.2141.
$$
The last number uses the [Ocean lower bound](OCEAN_SLOTS.md). The singleton estimate in [Core Norm](CORE_NORM.md) gave only $b_*\le\log T\log(7/c)/\log7$. In the possible case $c=T$ the new upper bound is still about $0.2051$. This concerns the additional harmonic cost on true-rate families. The [Stage 33](../G153.md) maximum capture over codes of arbitrary rates is a different optimization.

## Two corrections using the missing harmonic

With uniform averaging on seven symbols, set
$$
 K_z(t)=7\mathbf1_{t=0}-z\cos(6\pi t/7),\qquad
 V(y)=y^2+|y|^3.
$$
For displacements $t_1,\ldots,t_n$ start at $Y_0=1$ and put
$$
 z_i=\begin{cases}2&|Y_{i-1}|\le1,\\3&|Y_{i-1}|>1,\end{cases}
 \qquad Y_i=Y_{i-1} K_{z_i}(t_i)/A .
$$
Then $|Y_i|\le5/A<5/4$ since $A>4$ and $\max|K_3|=4$. For every $x$, $A^nY_n(y-x)$ reproduces evaluation at $x$ against all functions supported in Fourier on $B^n$, $B=\{0,\pm1,\pm2\}$. Integrate the last coordinate first. Its cosine is orthogonal to the test on that line and its coefficient depends only on earlier coordinates. The delta term evaluates that coordinate exactly. Iterate backwards.

For an independent uniform next symbol we have
$$
 c\,\mathbb E[V(Y_i)\mid Y_{i-1}=y]\le V(y). \tag{2}
$$
The multiplier on the square is $(7-2z+z^2/2)/5$, equal to 1 or 1.1. The multiplier on the absolute cube is
$$
 \frac{(7-z)^3+2z^3\sum_{j=1}^3|\cos(6\pi j/7)|^3}{35 A}.
$$
It is below 1 for $z=2$ and below 0.84 for $z=3$. Indeed $A>4.031$ from $c>3.25$, and the three absolute cosines are below $0.901,0.624,0.223$ respectively. The [rational check](../checks/switch_kernel.py) verifies the constants. The cosine bounds follow by sign changes of $8x^3+4x^2-4x-1$ on $(-.901,-.9),(.623,.624),(-.223,-.222)$, which isolate the three nontrivial real cosine values of seventh roots. Thus for $|y|>1$ the decrease in the cubic term pays for the extra square.

Every reproducer has uniform second moment at least $5^n$ by Parseval on the $5^n$ required coefficients. Our second moment is at most $2A^{2n}c^{-n}=2\cdot5^n$ by (2), together with a supremum bound $(5/4)A^n$. Among fixed one-site kernels repeated at every coordinate, equality in the second moment exponent requires the orthogonal projection $K_2$, whose peak is $5>A$. Parseval limits this particular second moment argument. It gives no lower bound on the loss of a positive completion.

## Simultaneous bounds on every output

Take $m$ blocks of length $d$ with $m,d\to\infty$, $n=md$, and a maximum separated block code of size $D\le c^d$. As in [Causal](CAUSAL.md), independently translate the block code at every node by a uniform word. Every realization is separated at the first differing block. For a fixed output $y$ assign each depth-$j$ prefix the signed weight $Y_{jd}$ of its displacement from $y$ (use $y$ minus the prefix). Write $S_j$ for the sum of signed weights and $L_j$ for the sum of $V$ of the weights at that level. Start with $S_0=1,L_0=2$.

Condition on the tree through level $j-1$. For any parent each individual child displacement on the new block is uniform. Siblings may be dependent. Different parents are independent. By (2) and the unit mean of each kernel,
$$
 \mathbb E[L_j\mid\text{past}]\le D c^{-d} L_{j-1}\le L_{j-1},\qquad
 \mathbb E[S_j\mid\text{past}]=D A^{-d} S_{j-1}.
$$
The multiplier on $S_{j-1}$ is below one since $c\le T<5$. Each parent's contribution to $L_j$ is in $[0,4D]$. The conditional exponential moment at $1/(4D)$ is bounded using $e^t\le1+(\exp(1)-1)t$ on $[0,1]$ and independence. Thus except with probability $e^{-h}$,
$$
 L_j\le 2L_{j-1}+4Dh .
$$
For a parent's signed contribution $Z$, Cauchy gives $Z^2\le D$ times its contribution to $L_j$. Summing conditional variances costs at most $D L_{j-1}$, and centered contributions have magnitude at most $3D$. [Scalar Bernstein](https://arxiv.org/pdf/1004.4389#page=23) on both tails gives, except with probability $2e^{-h}$,
$$
 |S_j|\le |S_{j-1}|+\sqrt{2hD L_{j-1}}+2Dh .
$$
Take $h=\log(6m7^n)$. A union bound over levels and outputs gives a tree satisfying both estimates everywhere. Then $L_j\le2^m(2+4Dh)$ and $|S_m|\le e^{O(m+d+\log n)}=e^{o(n)}$. Square lengths suffice for the limit. To cover every length use $m=d=\lfloor\sqrt n\rfloor$ on the square part and pad by fixed letters with independent uniform face factors, costing $e^{o(n)}$.

## The completion

On the block tree let $W(y)=A^n S_m(y)$, and $H=\max_y W(y)$. Uniform averaging gives $H\ge M$ and reproduction gives $\mathbb E_y W(y)g(y)=\sum_{x\in C}g(x)$ for every bandlimited $g$. Therefore
$$
 p(y)=\frac{7^n\mathbf1_C(y)+H-W(y)}{7^n H}
$$
is nonnegative, normalized and integrates every such $g$ to its uniform average. This proves (1) and $D(\mu_C\Vert p)\le\log(H/M)$. Only the final completion needs positivity. The correction may use both signs.

The heptagon constants matter. On exact pentagon and keyed pentagon products the uniform code law itself already lies on the corresponding face by theta saturation, so no positive lower loss is implied. The proof assumes neither a complementary capacity identity nor a face model for Haemers graphs.

## Why a second moment stalls even for a joint correction

Here $P=I+A(C_7)/(2\cos(\pi/7))$ with $A(C_7)$ the adjacency matrix. This is a statement about the actual random tree, including the option to choose a single signed correction after seeing the whole tree. With probability tending to one, **every** real $W$ reproducing $\sum_{x\in C}g(x)$ against the band has
$$
 (\mathbb E_y W(y)^2)^{1/2}\ge A^n e^{-o(n)}. \tag{3}
$$
We use block lengths as above before padding. In the simultaneous upper bound we can double $h$ to obtain probability tending to one too.

The last block code has a nonzero character $\xi\in B^d$ with unnormalized character sum $s\ne0$. Otherwise its uniform law is on the face, and applying $P^{\otimes d}$ at a codeword gives $1/D=T^{-d}$ by separation. This is impossible since $T^d$ is irrational: the conjugation sending $\cos(\pi/7)$ to $\cos(3\pi/7)$ sends $T=7\cos(\pi/7)/(1+\cos(\pi/7))$ to a smaller positive number. The norm of the nonzero cyclotomic integer $s$ has absolute value at least one and the five other conjugates have modulus at most $D$. Thus $|s|\ge D^{-5}$.

Condition on the $N=D^{m-1}$ parent words $x$ of length $l=n-d$. Their last translations induce independent uniform seventh roots $z_x$ at $\xi$. The required Fourier coefficients of $W$ on the slice $(\eta,\xi)$, $\eta\in B^l$, up to conjugation, are the entries of $sFz$, where $F_{\eta x}=\chi_\eta(x)$. Put $G=F^*F$. Then
$$
 \mathbb E[z^*Gz]=\operatorname{tr}G=N5^l,\qquad
 \operatorname{Var}(z^*Gz)=\sum_{x\ne y}|G_{xy}|^2
 \le 7^l N5^l.
$$
Expand the off-diagonal terms using independence and zero second moments of the roots. The last inequality holds since $F$ is a submatrix of the full unnormalized Fourier transform. The relative variance is at most $(7/5)^l/N$, exponentially small. Chebyshev and Parseval give (3), since $d=o(n)$. This argument uses only fresh randomness in the last block.

Consequently a bound on the **absolute** peak cannot improve the exponent for typical trees. The positive completion only needs an **upper** peak. If a face law dominates $1_C/H$, then $W=7^n1_C+H-7^nHp$ reproduces the sum and is bounded above by $H$. Thus improving $H$ exponentially on these same trees would require a negative part with root mean square at least $A^n e^{-o(n)}$. Large negative values correspond to extra mass in the completion and are allowed. Alternatively one could correlate the final translations to change the Fourier slice. Neither conclusion rules out an improvement in unrestricted capacity.

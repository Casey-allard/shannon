# How much does an unbalanced physical letter cost?

Let $T=7\cos(\pi/7)/(1+\cos(\pi/7))$. Let $C$ be any nonempty independent set in $C_7^{\boxtimes n}$ and $X$ uniform on $C$. Let $Z$ be any jointly distributed finite random variable. Write $p_{j,z}$ for the law of $X_j$ given $Z=z$ and $\widehat p(k)=\sum_{i=0}^6p_i e^{2\pi iki/7}$. With natural logarithms,

$$
\log |C|-I(X;Z)\ \le\ n\log T-\frac1{500}\sum_{j=1}^n\mathbb E_Z\max_{k\in\{1,2,3\}}|\widehat p_{j,Z}(k)|^2.
$$

In particular, if a sequence of physical codes approaches the theta rate, almost every coordinate must have a nearly uniform distribution, in mean square. This also holds after conditioning on any common observation that reveals $o(n)$ nats. The next converse question is whether physical independence forces a bias cost that exceeds the information revealed by some observation by a positive amount per use.

## Paying for a single Fourier bias

Let $F=I+cA(C_7)$, $c=(2\cos(\pi/7))^{-1}$ and $a=1+2c=7/T$. Use a Gram representation of $F$ by seven unit vectors $g_i$. Distinguishable letters have orthogonal vectors. The normalized sum of the vectors is a unit handle $h$ with $|\langle h,g_i\rangle|^2=a/7$. For a given probability law $p$ we construct a legal Gram matrix and handle with

$$\sum_i p_i\log |\langle h,g_i\rangle|^2\ \ge\ -\log T+\frac1{500}\max_{k\in\{1,2,3\}}|\widehat p(k)|^2.$$

Choose a maximizing $k$ and a phase such that $u_i=\cos(2\pi ki/7+\phi)$ has $p$-mean $m=|\widehat p(k)|$. Take $t=m/100$. We use $2<a<2.2$, $\lambda_2=1+2c\cos(4\pi/7)>0.74$, $\lambda_1\ge\lambda_2$, and $0.44<b=2\cos(3\pi/7)<0.45$. These coarse rational inequalities follow, for example, by bounding the cosine Taylor series through degrees eight and ten on $[0,1.8]$ with $3.14159<\pi<3.14160$.

For $k=1,2$ keep $F$ and use the normalized linear combination with coefficients $1+tu_i$. Since $Fu=\lambda_k u$, $\sum u_i=0$ and $\sum u_i^2=7/2$, its expected log gain over the constant handle is

$$2\sum_i p_i\log(1+t s u_i)-\log(1+s t^2/2),\qquad s=\lambda_k/a\in(1/3,1].$$

From $\log(1+x)\ge x-x^2$ for $|x|\le1/2$ and $\log(1+x)\le x$, this is at least $(2/3)tm-3t^2\ge m^2/500$.

For $k=3$ put $B_{i,i+1}=B_{i+1,i}=\cos(6\pi(i+1/2)/7+\phi)$ with cyclic indices and all other entries zero. Then $B\mathbf1=b u$ and $\|B\|\le2$. Let $P$ be the projection onto the two zero eigenvectors of $F$ at frequencies $\pm3$. We have $PBP=0$ because $B$ only connects frequencies differing by $\pm3$, whereas the differences within the kernel are $0,\pm1$. Set

$$F_t=\frac{F+tB+8t^2I}{1+8t^2}.$$

This matrix retains unit diagonal and orthogonality on distinguishable pairs. On $I-P$ the numerator is bounded below by $(\lambda_2-2t)I\ge I/2$. Its off-diagonal block has norm at most $2t$, and its block on $P$ equals $8t^2 I$. The Schur complement gives positive semidefiniteness, including the case $t=0$.

Use the normalized sum of the Gram vectors of $F_t$. Since $\sum_i u_i=0$, the expected log gain equals

$$2\sum_i p_i\log\left(1+\frac{8t^2+btu_i}{a}\right)-\log(1+8t^2/a)-\log(1+8t^2).$$

Here $|(8t^2+btu_i)/a|\le 0.27t$. Applying the same logarithm inequalities gives the lower bound $(2b/a)tm-10t^2$. Since $2b/a>0.4$ and $t=m/100$, the gain is at least $m^2/500$. This variation of the Gram representation detects the frequency on which the original Gram matrix vanishes.

## From one letter to arbitrary codes

For each $z$ of positive probability use the improved representation for each one-letter law $p_{j,z}$. Tensor the vectors and handles across the coordinates. The product vectors indexed by codewords are orthonormal. Hence the squared overlaps $q_z(x)=\prod_j |\langle h_j,g_{j,x_j}\rangle|^2$ sum to at most one over $x\in C$. The log-sum inequality yields $H(X\mid Z=z)\le-\mathbb E[\log q_z(X)\mid Z=z]$. Applying the single-letter estimate and averaging over $z$ proves the theorem.

## Consequences for binary encoders

If the uniform codeword has each letter probability an integer multiple of $1/q$, then each coordinate has $\sum_i(p_i-1/7)^2\ge r(7-r)/(7q^2)$, where $r$ is the remainder of $q$ modulo seven. The closest histogram to uniform divides the $q$ counts as evenly as possible. Parseval gives $\max_{k=1,2,3}|\widehat p(k)|^2\ge (7/6)\sum_i(p_i-1/7)^2$. Thus

$$|C|^{1/n}\le T\exp\!\left(-\frac{r(7-r)}{3000q^2}\right).$$

In particular, an injective zero-error encoder using every binary message, with each output letter a deterministic table on at most $R$ independent binary linear observations, satisfies this strict cap with $q=2^R$. The formula covers every fixed $R$ and every block length. At small rank the earlier direct bounds are stronger. [Rank-three obstruction and rank-four example](../../primal/cycle3_bits/PAIR_DEPENDENT.md)

Growing input rank can still approach the true capacity. Let $B_R$ be the supremum of rates $|C|^{1/n}$ in this binary table model. For any physical $d$-code with $M$ words, take $l$ copies, index a subset with $2^{\lfloor l\log_2 M\rfloor}$ messages, and let each output table read all those binary bits. This gives a valid finite-rank code of rate at least $M^{1/d}2^{-1/(ld)}$. Since every such code is physical, $\sup_R B_R=\Theta(C_7)$. This equality does not identify a bounded-rank optimizer. To improve the global upper bound using the bias inequality would require information about unrestricted physical codes beyond these arithmetical denominators. [Affine directions at the theta optimum](README.md)

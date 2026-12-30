# What scalar and independent-coordinate tests miss

Use [shared masks](SHARED_MASK.md) with $q=2$ and mask law $\mu=\operatorname{Bern}(u)^{\otimes n}$. For a uniform set W of size M measure the raw response $R=M Z=1+d_S(W)$, so $\|R\|_2\ge1$. In [rare spectrum](RARE_SPECTRUM.md) the hidden conflicts were exposed by a single scalar tilt. Here even **all** scalar soft energies can agree exactly while the second moment differs exponentially. The construction also defeats optimizing one independent mask likelihood per site. We separate measurements of fixed sets, not their optimal rates.

## Scalar tests recover exactly the permutation average to polynomial precision

For $0\le t\le1$ the normalized likelihood test is
$$
 \frac{\mathbb E_{\operatorname{Bern}(t)^n} R}{(1+(t-u)^2/[u(1-u)])^{n/2}} .
$$
The numerator is M times the soft energy at t. Let $\bar R$ be the average of R over coordinate permutations. The supremum of these tests is between $\|\bar R\|_2/(n+1)$ and $\|\bar R\|_2$. The upper bound is Cauchy–Schwarz. For the lower bound choose a layer j contributing at least $1/(n+1)$ of the squared norm. The squared normalized likelihood times $\mu$ is iid with success probability
$$
 (t^2/u)/(t^2/u+(1-t)^2/(1-u)).
$$
Set this probability to $j/n$. Its binomial mass on j is at least $1/(n+1)$ by maximality. The inner product on that layer alone gives the result by nonnegativity. Arbitrary product tests below allow a different t at each site, equivalently any nonnegative product function of unit two-norm.

## Two small alphabets

Use four positions in a block over seven letters. In the first position choose a guard from $0,2,4$. For each guard take two words on the last three positions, the zero word and one unit vector. Use axes $(1,1,2)$ in A and $(1,2,3)$ in B. Both sets have size six. Their raw responses are
$$
 R_A=1+(2S_1+S_2)/3,\qquad R_B=1+(S_1+S_2+S_3)/3
$$
where the mask bits refer to data sites. Both scalar averages are $1+t$ at every t. With $v=u(1-u)$,
$$
 a^2=\|R_A\|_2^2=(1+u)^2+5v/9,
 \qquad b^2=\|R_B\|_2^2=(1+u)^2+v/3 .
$$
Write h for the largest product test on A. In the orthonormal basis $1,(S_i-u)/\sqrt v$ the two relevant coordinates have coefficient matrix
$$
 \begin{pmatrix}1+u&\sqrt v/3\\2\sqrt v/3&0\end{pmatrix}.
$$
Its determinant is nonzero, so the largest singular value is strictly below the Frobenius norm a. Thus $d=\max(h,b)<a$. All quantities multiply on Cartesian products (for h the maximization is over individual-site products). A full seven-letter site has raw response $1+2S_i$ and two-norm $B_0=\sqrt{1+8u}$.

## Keeping the target cardinality

Start with common base sets $W_n$ of size $T^{n+o(n)}$ with $n^{-1}\log\|R_W\|_2\to D$, $0\le D\le0.14$. Unconditionally one can take a product of full letters on a fraction $\log(T/3)/\log(7/3)$ of sites, rounded to an integer count, and independent triples elsewhere. Its D is this fraction times $\log B_0$, and a product test attains the norm. If $U_2=T$, one can instead take D zero by [ordinary-set sampling](FREE_NOTE.md#an-ordinary-set-characterization-at-every-level).

Plant alongside W either r copies of A or r copies of B, followed by m full letters, $4r+m=n$. Use one extra guard 0 on W and 2 on the planted branch. The two augmented sets have the same cardinality and identical soft energies for every scalar t. If the planted size is N, the new raw response is exactly
$$
 (M R_W+N R_{\rm plant})/(M+N).
$$
For $m/r\to x\in[1,3]$, the plant has exponentially smaller size since $(6\cdot7^3)^{1/7}<T$. Its contribution to the log norm per site on A is
$$
 f_a(x)=\frac{\log(6a)+x\log(7B_0)}{4+x}-\log T.
$$
The product tests on A and entire norm on B cost at most $f_d(x)$ for the plant term. We have $f_a(1)<0$, $f_a(3)>0.14$, and $f_d<f_a$. These comparisons follow already from $0.55<u<0.56$, $3.30<T<3.34$, $1.5<a<2$, $16<7B_0<17$. Choose x just above the unique crossing of D by $f_a$, so $f_d(x)<D<f_a(x)$, and round r to the nearest integer to $n/(4+x)$.

By positivity and the triangle inequality the A union has exponent $f_a(x)$ while the B union has exponent D. The best product test has exponent D for both choices of base described above, using the constant test for the lower bound when D is zero. This proves an unconditional separation on sets of the right size. Conditional on saturation it also converts a passing set into a failing one that still passes every normalized product test to exponential order. **Removing the plant restores the base.** This is why a separation on fixed inputs cannot decide the optimized exponent.

## How much can optimization lose?

Let $V=\lim_n(\min_P\|\bar Z(P)\|_2)^{-1/n}$ for arbitrary laws. The limit exists by submultiplicativity of the minimum. On a product law, averaging inside each block before full permutation averaging does not change the result, and further averaging contracts the norm. Thus $U_2\le V\le T$ by contraction and the first moment. The layer argument identifies V also by normalized scalar tests. Put $\lambda=\log(2/(1+\sqrt u))$ and $\gamma=\lambda/\log c$. Then
$$
 \boxed{\log(V/c)/(1+\gamma)\le \log(U_2/c)\le \log(V/c)}.
$$

Indeed any response Z is a nonnegative sum of indicators $1_{D\subset S}$ with total coefficient $a_j$ on supports of size j. Hence $\|Z\|_2\le\sum_j a_j u^{j/2}$. In the squared norm of the permutation average the j against j contribution is $a_j^2 u^j\mathbb E u^K$ where K counts sites in the first but not the second of two independent uniform j-subsets. Its mass function is
$$
 \Pr(K=k)=\binom jk\binom{n-j}k/\binom nj .
$$
The expectation is smallest at $j=m=\lfloor n/2\rfloor$. Indeed symmetry reduces to the first half, and increasing j by one toward m multiplies probabilities up to normalization by $(j+1)(n-j-k)/((j+1-k)(n-j))$, increasing in k and possibly adding a largest value. Hence the distribution shifts upward. At m the numerator sum weighted by $u^k$ is at least $(1+\sqrt u)^{2m}/(m+1)$ by Cauchy–Schwarz. The denominator is at most $2^n$. Consequently
$$
 \|Z\|_2^2\le 2(n+1)^3 e^{n\lambda}\|\bar Z\|_2^2 .
$$
Choose $N=\lceil 2(n+1)^3 e^{n\lambda}\rceil$ independent uniform permutations of a minimizing input. The expected squared norm of the average of their responses is at most $\|\bar Z\|_2^2+\|Z\|_2^2/N$. Assign a distinct separated guard to each permutation, uniformly choosing one branch, so the actual masked collision probability is the average divided by N. Guard length is $\gamma n+o(n)$ by [Free note](FREE_NOTE.md). Choosing a realization at most the expectation and taking inverse roots proves the claim. The comparison does not show $V=U_2$. It limits the possible loss from arranging conflicts across sites rather than just counting their distances.

Equivalently, $\log c\le\lambda\log U_2/(\lambda+\log(V/U_2))$. A proved separation of the **optimized** exponents would therefore amplify an upper bound. The construction on fixed inputs above does not give this premise.

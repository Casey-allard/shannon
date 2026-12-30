# How much of the harmonic extension test can a true-rate code pass?

[Cross](CROSS.md) asks for exact positive endpoint laws. A different way to use that face is to ask how much probability it can put on a separated set. B45 warns that the relaxed endpoint constraints can lose the entropy obstruction. Here we keep the actual set, and compare full positivity with tests allowing arbitrary coherent superpositions. [Causal](CAUSAL.md) sampled scalar tests. A net over the final amplitude here would cost exponentially in the length even for local dimension two. We sample before choosing the amplitude.

## The full dual

Let $U$ be uniform, $T=7/(1+2u)$, $u=1/(2\cos(\pi/7))$, $P=I+uA$, $B=\{0,\pm1,\pm2\}$. For a separated set $D$ of size $M$ define
$$
 a(D)=\max_{p\in\mathcal F_n} p(D)
 =\min\{\mathbb E_U g:g\ge1_D,\ \operatorname{supp}\widehat g\subseteq B^n\}.
$$
This is finite LP duality on the constant and real and imaginary Fourier equations in [All seven](ALL_SEVEN.md). In particular $a(D)\le M/T^n$ by taking $g(x)=\sum_{y\in D}P^{\otimes n}(x,y)$. Subexponential mass would suffice for equality. Necessity is open.

We can determine the exponent exactly for the following relaxation. Before selecting $D$, specify a PSD matrix $G(x)$ on each word with uniform mean $I$ and every entry supported in frequency on $B^n$. Allow the majorant $g(x)=\operatorname{tr}(H G(x))$ with **any** $H\succeq0$ chosen after seeing $D$. Require the library to include the diagonal block indexed by all $y$ with entries $T^nP^{\otimes n}(x,y)$. Arbitrarily many other tests can be joined by direct sum provided the total dimension $N$ satisfies $\log\log N=o(n)$. Write $a_G$ for the restricted minimum. The diagonal block gives $a_G(D)\le M/T^n$.

**Theorem.** For any such sequence of libraries, with $c=\Theta(C_7)$,
$$
 \lim_{n\to\infty}\left(\max_{D\text{ separated}}a_G(D)\right)^{1/n}=c/T.
$$
In fact some $D_n$ of size $c^{n+o(n)}$ have $\|\sum_{x\in D_n}G(x)\|\le T^n e^{o(n)}$. This implies the lower bound by tracing against $H$, since $\mathbb E_U g=\operatorname{tr} H$. The upper follows from $M\le c^n$.

## Proof of the operator bound

Every nonnegative scalar line with zero third Fourier coefficient has maximum at most $T$ times its average. Rotate the maximizing letter to zero and use the lower bound $-\cos(\pi/7)$ on the remaining cosines. Apply this to every quadratic form, including after averaging future letters. Thus the conditional uniform average $G_j$ given the first $j$ blocks of $d$ letters satisfies $0\preceq G_j\preceq T^{jd} I$.

Use $m=\lfloor n/d\rfloor$ blocks, each a maximum length-$d$ code of size $b\le T^d$. At every parent translate its entire list of children independently uniformly. Distinct paths separate at their first different block. For $S_j$ the sum of $G_j$ over these level-$j$ paths, $S_0=I$. Given the preceding levels, the contributions of the parents are independent PSD matrices bounded by $R_j I=b T^{jd} I$. Their sum has conditional expectation $b S_{j-1}$. Siblings need not be independent.

By the [matrix Chernoff bound of Tropp](https://arxiv.org/abs/1004.4389), or its exponential moment proof with parameter $1/R_j$, for $h=\log(2mN)$ we can simultaneously arrange
$$
 \|S_j\|\le (e-1)b\|S_{j-1}\|+h R_j
$$
at all levels. Indeed the conditional upper tail above this threshold is at most $N e^{-h}$ and a union bound suffices. Divide by $T^{jd}$. The resulting sequence is bounded by $e^m(1+mbh)$. Choose $d\to\infty$ with $d=o(n)$, so $\log b=O(d)$ and $\log h=o(n)$. Pad the remaining letters arbitrarily at cost at most $T^{n-md}$ by the line bound. The size assertion follows from the limit of the independence roots.

## What is left

The library can include the matrix of pairwise products of characters indexed by $\{0,1,2\}^n$ with the second character conjugated. This permits all sums of squares of such polynomials with arbitrary coefficients. It can also include arbitrary fixed high-dimensional correlated matrix tests satisfying the Fourier constraints. No independence across sites is required. On the pentagon the same proof uses the missing second harmonic and $T=\sqrt5$. An exact pentagon code, keyed or otherwise, already has $a(D)=1$ by the PSD equality case. This is a sampling statement for the cycle, with no new multiplicative graph parameter or claim on the complement or Haemers graph.

The identity alone does not compute $c$. For a strict gap one needs to construct a library in advance and cheaply cover **every** separated set without assuming its size bound. For an equality proof via the full face one must still produce a set with large $a(D)$. An exponential discrepancy between $a_G$ and $a$ on the sampled trees would require positive tests outside the library even with unrestricted final amplitudes. The naive diagonal list of all extreme rays has no demonstrated dimension estimate of the required kind.

## Choose the measurements after seeing the code

Fix block size limit $k=o(n)$ and local dimension bound $r$ with $\log r=o(n)$. Allow all partitions into such blocks. On each block choose any valid PSD matrix function as above of size at most $r$, tensor them, then use any joint positive amplitude $H$. Allow positive sums over choices. The theorem still holds with the required diagonal tests.

Take nets of admissible block functions in maximum operator norm at accuracy $e^{-n^2}$. By volume comparison the log of a net size for each dimension is at most $7^k r^2\log(1+2T^k e^{n^2})$, using the line bound. There are at most $n^n$ partitions, $r^n$ choices of dimensions and at most $n$ factors. Thus the log of total direct sum dimension is $e^{o(n)}$. Telescoping gives operator error at most $nT^n e^{-n^2}$ per word. Apply the theorem to the net and add this error times $M$ for the sum. There is no net over $H$. The larger global dimension allowance would not suffice for the local net argument.

## Where a strict loss would have to appear

For a library block with $\max_x\|G(x)\|\le T^{\alpha n}$, $0\le\alpha\le1$, replace $R_j$ by $b\min(T^{jd},T^{\alpha n})$. For simultaneous bounds on different blocks use the original $h$ with total dimension, summing the failure probabilities. After dividing by $b^j$ the error at level $j$ is at most
$$
 hb\exp\{\min(jd,\alpha n)\log T-j\log b\}
 \le hb\exp\{\alpha n(\log T-d^{-1}\log b)\}.
$$
Thus every normalized output of this block has average over the selected code at most $(T/c)^{\alpha n}e^{o(n)}$. If $c<T$, a cover at cost $(c/T)^n e^{o(n)}$ cannot come entirely from blocks with $\alpha\le1-\epsilon$ for fixed $\epsilon>0$. This bound concerns operator norms before taking the final amplitude. The scalar combination can have much smaller maximum than its library.

## Sharp directions inside a single test

Even the high eigenvalues of one fixed matrix function can be isolated. Put $L=T^{\alpha n}$ and $F(x)=G(x)1_{[0,L]}(G(x))$ by spectral calculus. Truncating can destroy the Fourier zeros. But every conditional uniform average of $F$ is bounded above both by $LI$ and by the corresponding average of $G$. These are the only bounds needed in the recursion. At the last partial block use a fresh uniform translation for each leaf and a single child per leaf, since the line bound need not hold on $F$ itself. Its contribution after dividing by $b^m$ is at most $(e-1)$ times the previous bound plus $h\min(T^n,L)/b^m$ with $h=\log(4(m+1)N)$. This has the same exponential estimate. Thus for the same selected tree and every $H\succeq0$,
$$
 \mathbb E_D\operatorname{tr}(H F(x))\le\operatorname{tr}(H)(T/c)^{\alpha n}e^{o(n)}.
$$
One may additionally impose the untruncated bound by a union bound. If $c<T$ and a cover costs $(c/T)^n e^{o(n)}$, for each fixed $\alpha<1$ the low eigenvalues therefore provide exponentially little even in total average over the code. All but an exponentially small fraction of its words need the high eigenvalues.

More generally consider a fixed test of dimension $N$ without requiring the diagonal block. If $N\le T^{\gamma n}$, $0\le\gamma<\alpha\le1$, the uniform fraction of words with eigenvalue above $L$ is at most $N/L$ by the mean trace. Every leaf of the random tree is uniform, so Markov ensures we may simultaneously keep that fraction on the code at most $4N/L$ and all the preceding operator bounds. On the other words a cover must use the truncated part alone. Consequently every cover of this code costs at least
$$
 (1-4N/L)(c/T)^{\alpha n}e^{-o(n)}.
$$
In particular a family of fixed tests of dimension $e^{o(n)}$ cannot yield a strict capacity loss by exponentially cheap covers. If $c<T$, recovering the full exponent for every code requires dimension at least $T^{n-o(n)}$. This concerns the size of the preassigned operator family, not the rank of a final amplitude, and it does not force $c<T$. For example the elementary diagonal family already has dimension $7^n$.
